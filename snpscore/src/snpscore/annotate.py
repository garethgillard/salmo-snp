"""Annotate a SNP list against a release: one row per kept input SNP, in input order, plus a validation report
(<out stem>.validation.json) and the rows that were dropped, with the reason (<out stem>.rejects.tsv)."""
from __future__ import annotations

import json
import os
import re
import uuid
from pathlib import Path

import duckdb

from . import assay, coding, motif
from .bbi import local
from .fasta import Fasta
from .formats import ACCEPTED, InputError, TooMany, detect, lit, q, source
from .score import output_options, scored, scoring_rules

FLANK = 35  # probe flank either side of the SNP (Axiom); also used for GC and repeat content
REMOTE_SAMPLE = 200  # with a remote genome (HTTP ranges) only this many SNPs get the sequence checks
ASSEMBLY_WARNING = 0.10  # (mismatch + strand_flip) / checked above this: probably ICSASG_v2 coordinates or other strand
WRITE_PART = 250_000  # SNPs per sorted part when writing a long list (write_in_order)
# SNPs annotated at once (chunk_size): a longer list is read and checked whole, then annotated in parts of its input
# order, each written in turn (G, 2026-12-01: "go with option 1", parts of 1M at the portal's 2 GB). 4M SNPs at once
# ran out of memory at 2 GB when the layers were joined; parts of 1M stay within it, whatever the list's length (5M in
# 11 minutes, 2.1 GB at the most). A part needs about 0.5 GB whatever its size, then 1.5 GB a million SNPs (at 1 GB,
# parts of 500,000 ran out of memory, of 333,000 did not).
CHUNK = 1_000_000  # at 2 GB


def chunk_size(memory_limit):
    """The SNPs of a part for a DuckDB memory limit ('2GB', '1024MB', '4GiB'): CHUNK at 2 GB, 333,333 at 1 GB, 2.3M at
    4 GB; at least CHUNK / 20."""
    m = re.fullmatch(r"\s*([0-9.]+)\s*([KMGT])I?B\s*", str(memory_limit).upper())
    gb = float(m[1]) * 1024 ** "KMGT".index(m[2]) / 1024 ** 2 if m else 2
    return max(CHUNK // 20, int(CHUNK * (gb - 0.5) / 1.5))
ERRORS = (  # shown instead of DuckDB's own text, which can quote SQL, file paths or input lines
    (duckdb.ConversionException, "A value in the file has the wrong type, e.g. text where a number is expected."),
    (duckdb.OutOfMemoryException, "The file is too large to annotate with the memory allowed here. Split it, or score it with the "
                                   "snpscore command, which can be given more (--memory)."),
    (duckdb.PermissionException, "The file is in a location that may not be read."),
    (duckdb.InvalidInputException, "The file could not be read as a SNP table: check the delimiter and the header, "
                                   "and that every row has the same number of columns."),
    (duckdb.IOException, "The file could not be read."),
)


def connect(read_dirs=(), write_dir=None, threads=2, memory_limit="2GB"):
    """A DuckDB connection that can only read and write files under read_dirs and write_dir (also its spill
    directory; without write_dir it never spills, so a query over memory_limit fails instead of writing the rows to
    DuckDB's default .tmp in the working directory), has no network or extension loading, and can't change these
    settings."""
    dirs = {str(Path(d).resolve()) for d in [*read_dirs, *([write_dir] if write_dir else [])]}  # DuckDB refuses symlinks
    # DuckDB 1.2.2 refuses files in a listed folder when one of its subfolders is listed too, so list only the outer one
    dirs = [d for d in dirs if not any(d.startswith(other + os.sep) for other in dirs)]
    con = duckdb.connect()
    con.execute("SET allowed_directories = ?", [dirs])  # must come before enable_external_access = false
    spill = ""  # '' = no spilling: allowed_directories does not cover DuckDB's own temp files
    if write_dir:  # spill into the listed folder that holds write_dir: a nested temp_directory blocks its parent's files
        write = str(Path(write_dir).resolve())
        spill = next(d for d in dirs if write == d or write.startswith(d + os.sep))
    con.execute("SET temp_directory = ?", [spill])
    con.execute(f"SET memory_limit = {lit(memory_limit)}")
    con.execute(f"SET threads = {int(threads)}")
    for setting in ("autoinstall_known_extensions", "autoload_known_extensions", "enable_external_access"):
        con.execute(f"SET {setting} = false")
    con.execute("SET lock_configuration = true")
    return con


def user_message(error):
    return next((m for cls, m in ERRORS if isinstance(error, cls)), "The file could not be annotated. " + ACCEPTED)


def read_snps(con, path, known, alias=None, max_snps=None, rsid=None, flank_keys=None, lift=None, genome=None,
              older="ICSASG_v2"):
    """Load a SNP file into table `snps` (idx = input row, chrom, pos, then the other columns) and the rows that can't
    be used into `rejects` (row, chrom, pos, ..., reason). Chromosome names go through `alias` (alias.parquet);
    `known` lists the release's chromosomes. With `rsid` (rsid.parquet), a row whose id is an rs ID is placed on
    Ssal_v3.1 when it has no position, or moved there when its position is the rs ID's ICSASG_v2 position
    (column position_source; alleles complemented where the two assemblies' strands differ). With `flank_keys`
    (flank_keys.parquet, I18), the input's positions are taken to be on another assembly: each row is placed by its
    flank sequence (placement.place, checked against `genome`, a snpscore.fasta location), else by its rs ID (from id,
    or a 'dbSNP RS ID' column beside an Axiom probe set id), else rejected with the flank's reason (placement.MISSES);
    a row whose flank the genome contradicts, at the flank's site or at its rs ID's, is rejected (flank_genome_mismatch).
    Where both place a row and disagree, the flank's position is kept and position_source names the rs ID's; the
    report's `flank` block counts the agreement. With `lift` (a conversion table, I19: its path, or {file, label,
    aliases} as the manifest's liftover entries), the positions are on that assembly (ICSASG_v2 by default): each is
    converted (liftover.lift; position_source '<label> <chrom>:<pos>'), else placed by its rs ID, else rejected
    (liftover_unmapped). `older` names the older assembly of the rs ID table's v2_* columns (ICSASG_v2; Omyk_1.0 for
    rainbow trout), as position_source writes it. Returns the counts."""
    layout = detect(path)
    limit = int(max_snps) + 1 if max_snps else None
    con.execute(f"CREATE OR REPLACE TABLE raw AS SELECT row_number() OVER () AS idx, * FROM ({source(path, layout, limit)})")
    rows = con.execute("SELECT count(*) FROM raw").fetchone()[0]
    if max_snps and rows > max_snps:
        raise TooMany(f"The file has more than {max_snps:,} SNPs, the most scored here at once. Split it, or score it "
                      "with the snpscore command.")
    by_flank = None
    if flank_keys:
        from . import placement
        by_flank = placement.place(con, flank_keys, genome=genome)
        if by_flank is None:
            raise InputError("Placing by flank sequence needs a column of probe or flank sequences (Axiom 'Flank', "
                             "Illumina 'SourceSeq' or 'TopGenomicSeq', with the SNP as [A/B]).")
    lifted = None
    if lift:
        from . import liftover
        spec = lift if isinstance(lift, dict) else {"file": lift}
        label = spec.get("label", "ICSASG_v2")
        lifted = liftover.lift(con, spec["file"], label=label, aliases=spec.get("aliases"))
    cols = [r[0] for r in con.execute("DESCRIBE raw").fetchall()]
    con.execute("CREATE OR REPLACE TEMP TABLE known AS SELECT unnest(?::VARCHAR[]) AS chrom", [list(known)])
    mapped, join, warning = "trim(r.chrom)", "", "NULL"
    if alias:
        mapped, join = "coalesce(a.chrom, trim(r.chrom))", f"LEFT JOIN read_parquet({lit(alias)}) a ON a.alias = lower(trim(r.chrom))"
        warning = "a.warning" if "warning" in parquet_columns(con, alias) else "NULL"
    rs_col = "id" if "id" in cols else None
    rs_sql = lambda c: f"regexp_full_match(lower(trim(r.{q(c)})), 'rs[0-9]+')"  # noqa: E731
    rs_rows = lambda c: con.execute(f"SELECT count(*) FROM raw r WHERE {rs_sql(c)}").fetchone()[0]  # noqa: E731
    if by_flank and not (rs_col and rs_rows(rs_col)):  # an Axiom manifest's id is its probe set's: rs IDs are apart
        rs_col = next((c for c in cols if c.lower() in placement.RS_COLUMNS), rs_col)
    is_rs = rs_sql(rs_col) if rs_col else "false"
    use_rs = rsid and rs_col and rs_rows(rs_col) > 0
    x = ("x.chrom AS x_chrom, x.pos AS x_pos, x.ref AS x_ref, x.v2_chrom, x.v2_pos, x.v2_ref" if use_rs else
         "NULL::VARCHAR AS x_chrom, NULL::BIGINT AS x_pos, NULL::VARCHAR AS x_ref, NULL::VARCHAR AS v2_chrom, "
         "NULL::BIGINT AS v2_pos, NULL::VARCHAR AS v2_ref")
    if use_rs:
        join += f" LEFT JOIN read_parquet({lit(rsid)}) x ON {is_rs} AND x.rs = try_cast(substr(trim(r.{q(rs_col)}), 3) AS BIGINT)"
    # placed by flank sequence: the rs ID never moves it; contradicted by the genome: the rs ID doesn't place it either
    kept = "_flank IN ('flank', 'flank_genome_mismatch')" if by_flank else "false"
    alleles = "ref" in cols and "alt" in cols
    flip = ", ".join(f"CASE WHEN flip THEN translate(upper({c}), 'ACGT', 'TGCA') ELSE {c} END AS {c}"
                     for c in ("ref", "alt") if c in cols)
    key = "chrom, pos" + (", upper(ref), upper(alt)" if alleles else "")
    con.execute(f"""CREATE OR REPLACE TABLE checked AS
        WITH j AS (SELECT r.idx, nullif({mapped}, '') AS m_chrom, -- whole numbers only: no rounding of 100.5 or 2.9e7
                          CASE WHEN regexp_full_match(trim(r.pos), '[0-9]+') THEN try_cast(trim(r.pos) AS BIGINT) END AS m_pos,
                          {warning} AS alias_warning, {is_rs} AS is_rs, {x},
                          r.chrom AS input_chrom, r.pos AS input_pos, r.* EXCLUDE (idx, chrom, pos) FROM raw r {join}),
        p AS (SELECT * EXCLUDE (x_chrom, x_pos, x_ref, v2_chrom, v2_pos, v2_ref),
                     CASE WHEN x_chrom IS NULL OR {kept} THEN NULL
                          WHEN m_chrom IS NULL OR m_pos IS NULL THEN 'rsid'
                          WHEN m_pos = v2_pos AND NOT (m_chrom = x_chrom AND m_pos = x_pos)
                               AND (m_chrom = v2_chrom OR m_chrom NOT IN (SELECT chrom FROM known))
                               THEN {lit(older + ' ')} || trim(input_chrom) || ':' || m_pos END AS position_source,
                     x_chrom, x_pos, coalesce(v2_ref <> x_ref AND translate(v2_ref, 'ACGT', 'TGCA') = x_ref, false) AS v2_flip
              FROM j),
        c AS (SELECT idx, CASE WHEN position_source IS NULL THEN m_chrom ELSE x_chrom END AS chrom,
                     CASE WHEN position_source IS NULL THEN m_pos ELSE x_pos END AS pos,
                     * EXCLUDE (idx, m_chrom, m_pos, x_chrom, x_pos, v2_flip), x_chrom AS rs_chrom, x_pos AS rs_pos,
                     starts_with(position_source, {lit(older + ' ')}) AND v2_flip AS flip FROM p),
        d AS (SELECT * {f"REPLACE ({flip})" if flip else ""} FROM c)
        SELECT *,
               CASE WHEN chrom IS NULL AND is_rs AND position_source IS NULL THEN 'unknown_rsid'
                    WHEN chrom IS NULL THEN 'missing_chrom' WHEN pos IS NULL OR pos < 1 THEN 'bad_pos'
                    WHEN chrom NOT IN (SELECT chrom FROM known) THEN 'unknown_chrom'
                    WHEN row_number() OVER (PARTITION BY {key} ORDER BY idx) > 1 THEN 'duplicate' END AS reason
        FROM d""")
    if by_flank:  # placed by flank sequence (I18): say so; the rows it could not place, unless their rs ID did, say why
        con.execute("""UPDATE checked SET position_source = CASE WHEN rs_chrom = chrom AND rs_pos = pos OR rs_chrom IS NULL
                       THEN 'flank' ELSE 'flank; rs ID at ' || rs_chrom || ':' || rs_pos END WHERE _flank = 'flank'""")
        con.execute("UPDATE checked SET reason = _flank WHERE _flank <> 'flank' AND position_source IS NULL "
                    "AND reason IN ('missing_chrom', 'bad_pos', 'unknown_rsid')")
        if use_rs and by_flank["genome"] == "checked":  # a row its rs ID places: its flank, if any, must be the genome's
            bad = placement.contradicted(genome, con.execute(f"""SELECT idx, {q(by_flank['column'])}, chrom, pos, NULL
                FROM checked WHERE _flank IN ('flank_too_short', 'flank_unknown_site') AND position_source = 'rsid'
                AND coalesce(reason, 'duplicate') = 'duplicate' ORDER BY chrom, pos""").fetchall())  # either strand: no key
            if isinstance(bad, str):
                by_flank["genome"] = bad  # not all checked, so none is said to be
            elif bad:  # rejected; then the duplicates again, so a rejected row isn't the 'first' of a site and drops none
                con.execute("UPDATE checked SET reason = 'flank_genome_mismatch' WHERE idx IN (SELECT unnest(?::BIGINT[]))", [bad])
                con.execute(f"""UPDATE checked SET reason = CASE WHEN idx IN (SELECT idx FROM (SELECT idx, row_number() OVER
                                (PARTITION BY {key} ORDER BY idx) AS n FROM checked WHERE coalesce(reason, 'duplicate') = 'duplicate')
                                WHERE n > 1) THEN 'duplicate' END WHERE coalesce(reason, 'duplicate') = 'duplicate'""")
        if use_rs:  # both methods, side by side (where they disagree the flank's wins, for now: DECISIONS #36)
            by_flank["rsid"] = dict(zip(("same", "different", "flank_only", "rsid_only", "genome_mismatch"), con.execute("""
                SELECT count(*) FILTER (WHERE _flank = 'flank' AND rs_chrom = chrom AND rs_pos = pos),
                       count(*) FILTER (WHERE _flank = 'flank' AND (rs_chrom <> chrom OR rs_pos <> pos)),
                       count(*) FILTER (WHERE _flank = 'flank' AND rs_chrom IS NULL),
                       count(*) FILTER (WHERE _flank <> 'flank' AND position_source IS NOT NULL
                                        AND reason IS DISTINCT FROM 'flank_genome_mismatch'),
                       count(*) FILTER (WHERE _flank <> 'flank' AND position_source IS NOT NULL
                                        AND reason = 'flank_genome_mismatch') FROM checked""").fetchall()[0]))
    if lifted:  # converted from another assembly (I19): say from where; the rows it could not convert, unless an rs ID did, say why
        con.execute("UPDATE checked SET position_source = _lift WHERE _lift <> 'liftover_unmapped' AND position_source IS NULL")
        con.execute("UPDATE checked SET reason = 'liftover_unmapped' WHERE _lift = 'liftover_unmapped' AND position_source IS NULL "
                    "AND reason IN ('missing_chrom', 'bad_pos', 'unknown_rsid')")
    placed = con.execute("SELECT count(*) FROM checked WHERE position_source IS NOT NULL AND reason IS NULL").fetchone()[0]
    helper = "input_chrom, input_pos, reason, alias_warning, is_rs, flip, rs_chrom, rs_pos" + ("" if placed else ", position_source") \
        + (", _flank" if by_flank else "") + (", _lift" if lifted else "")
    con.execute(f"CREATE OR REPLACE TABLE snps AS SELECT * EXCLUDE ({helper}) FROM checked WHERE reason IS NULL")
    extra = "".join(f", {c}" for c in ("id", "ref", "alt") if c in cols)
    con.execute(f"""CREATE OR REPLACE TABLE rejects AS SELECT idx AS row, input_chrom AS chrom, input_pos AS pos{extra}, reason
                    FROM checked WHERE reason IS NOT NULL""")

    def fetch(sql):
        return con.execute(sql).fetchall()

    kept = fetch("SELECT count(*) FROM snps")[0][0]
    report = {
        "format": layout["format"],
        "rows_read": rows,
        "snps_kept": kept,
        "rejected": dict(fetch("SELECT reason, count(*) FROM rejects GROUP BY 1 ORDER BY 2 DESC, 1")),
        "unknown_chromosomes": [{"name": n[:40], "rows": c} for n, c in fetch(
            "SELECT input_chrom, count(*) FROM checked WHERE reason = 'unknown_chrom' GROUP BY 1 ORDER BY 2 DESC, 1 LIMIT 10")],
        "aliases_applied": [{"from": a[:40], "to": b, "rows": c} for a, b, c in fetch(
            """SELECT trim(input_chrom), chrom, count(*) FROM checked WHERE chrom <> trim(input_chrom)
               AND position_source IS NULL GROUP BY 1, 2 ORDER BY 3 DESC, 1 LIMIT 50""")],
        "columns_renamed": {h: n for h, n in zip(layout["header"], layout["names"]) if n and n.startswith("in_")},
        "columns_dropped": layout["dropped"],
    }
    warnings = fetch("""SELECT trim(input_chrom), chrom, count(*), any_value(alias_warning) FROM checked
                        WHERE alias_warning IS NOT NULL GROUP BY 1, 2 ORDER BY 3 DESC, 1""")
    if warnings:
        report["alias_warnings"] = [{"from": a[:40], "to": b, "rows": c, "message": m} for a, b, c, m in warnings]
    if use_rs:
        report["rsid"] = dict(zip(("placed", "moved_from_icsasg_v2", "alleles_complemented", "unknown"), fetch(
            f"""SELECT count(*) FILTER (WHERE position_source = 'rsid' AND reason IS NULL),
                      count(*) FILTER (WHERE starts_with(position_source, {lit(older + ' ')}) AND reason IS NULL),
                      count(*) FILTER (WHERE flip AND reason IS NULL), count(*) FILTER (WHERE reason = 'unknown_rsid')
               FROM checked""")[0]))
    if by_flank:
        report["flank"] = {k: v for k, v in by_flank.items() if k != "column"}
    if lifted:
        report["liftover"] = {"from": label, **lifted}
    report["duplicates_merged"] = report["rejected"].get("duplicate", 0)
    if alleles:
        report["indels"], report["multiallelic"] = fetch("""SELECT count(*) FILTER (WHERE (length(ref) <> 1 OR length(alt) <> 1)
            AND NOT contains(alt, ',')), count(*) FILTER (WHERE contains(alt, ',')) FROM snps""")[0]
    con.execute("DROP TABLE raw; DROP TABLE checked")  # free their memory for large lists
    return report


def parquet_columns(con, parquet):
    return [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet({lit(parquet)})").fetchall()]


def rsid(release_dir, rs):
    """Where an rs ID ('rs863754587' or 863754587) is, from the release's rsid.parquet (EVA release 9): a dict with
    rs, chrom, pos, ref, alt (Ssal_v3.1) and v2_chrom, v2_pos, v2_ref, v2_alt (ICSASG_v2, None when not placed there
    once), or None when the release doesn't have it."""
    release = Path(release_dir).resolve()
    number = str(rs).strip().lower()
    number = number[2:] if number.startswith("rs") else number
    if not number.isdigit() or not (release / "rsid.parquet").exists():
        return None
    con = connect([release])
    try:
        rel = con.execute(f"SELECT * FROM read_parquet({lit(release / 'rsid.parquet')}) WHERE rs = ?", [int(number)])
        row = rel.fetchone()
        return None if row is None else {**dict(zip([d[0] for d in rel.description], row)), "rs": f"rs{int(number)}"}
    finally:
        con.close()


def assembly_names(manifest):
    """(assembly, older assembly of the rs ID table, an example of the chromosome names accepted) of a release."""
    assembly = manifest.get("assembly") or "Ssal_v3.1"
    older = (manifest.get("rsid") or {}).get("older") or "ICSASG_v2"
    prefix = (manifest.get("species") or {}).get("prefix") or "ssa"
    sizes = list(manifest.get("chrom_sizes") or [])
    numbered = [c for c in sizes if c.isdigit()]
    span = "of the release" if not numbered else numbered[0] if len(numbered) == 1 else f"{numbered[0]}-{numbered[-1]}"
    last = numbered[-1] if numbered else "1"
    return assembly, older, f"{assembly} chromosomes {span} or their aliases (e.g. {last}, chr{last}, {prefix}{last})"


def no_snps_message(report, manifest=None):
    if report["rejected"].get("unknown_rsid") == report["rows_read"]:
        return ("None of the rs IDs are in this release's EVA release 9 table (or they are placed more than once). "
                "Add chrom and pos columns, or check the IDs.")
    names = ", ".join(f"'{u['name']}' ({u['rows']})" for u in report["unknown_chromosomes"][:3])
    if names:
        return (f"No SNPs are on {assembly_names(manifest or {})[2]}. "
                f"Most common chromosome names in the file: {names}.")
    return "No SNPs have a chromosome and a whole-number position. " + ACCEPTED


# Each layer type is one query on the narrow table `pos` (idx, chrom, pos, ref, alt) giving idx plus the layer's columns.

def interval_sql(name, cols, parquet, layer):
    # ASOF picks the last interval starting before pos; it's a hit if it also ends at or after pos. With `interpolate`,
    # each <column> (its value at start) is interpolated linearly towards <column>_next (its value at end).
    hit = 'l."end" >= s.pos'
    if layer.get("interpolate"):
        values = "".join(f""", CASE WHEN {hit} THEN round(l.{q(c)} + (s.pos - l.start) / (l."end" - l.start)
                                       * (l.{q(c + '_next')} - l.{q(c)}), 3) END AS {q(name + '_' + c)}"""
                         for c in cols if not c.endswith("_next"))
    else:
        values = "".join(f", CASE WHEN {hit} THEN l.{q(c)} END AS {q(name + '_' + c)}" for c in cols)
    if layer.get("id"):
        values += f""", CASE WHEN {hit} THEN l.chrom || ':' || l.start || '-' || l."end" END AS {q(name + '_id')}"""
    return f"""SELECT s.idx, coalesce({hit}, false) AS {q(name)}{values}
               FROM pos s ASOF LEFT JOIN read_parquet({lit(parquet)}) l ON s.chrom = l.chrom AND s.pos > l.start"""


def nearest_sql(name, cols, parquet, layer):
    # Three ASOF joins instead of a range join: the nearest feature ending before pos (up), the nearest starting at or
    # after it (down), and a feature containing it (body: of the features in start order, those that end beyond all
    # earlier ones; the first of them ending at or after pos contains it if it starts before pos, and has the lowest
    # start of all features that do). Ties go to the lower start, as features are ranked by distance, start.
    values = "".join(f", g.{q(c)} AS {q(name + '_' + c)}" for c in cols)
    tie = "".join(f", {q(c)}" for c in cols)  # features with the same start and end: lowest values first
    return f"""
        WITH f AS (SELECT * FROM read_parquet({lit(parquet)})),
        body AS (SELECT * EXCLUDE (prev) FROM (
                     SELECT *, max("end") OVER (PARTITION BY chrom ORDER BY start, "end"{tie}
                                                ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS prev FROM f)
                 WHERE prev IS NULL OR "end" > prev),
        up AS (SELECT * FROM f QUALIFY row_number() OVER (PARTITION BY chrom, "end" ORDER BY start{tie}) = 1),
        down AS (SELECT * FROM f QUALIFY row_number() OVER (PARTITION BY chrom, start ORDER BY "end"{tie}) = 1),
        j AS (SELECT s.idx, CASE WHEN b.start < s.pos THEN 0 END AS d0, s.pos - u."end" AS du, d.start + 1 - s.pos AS dd,
                     b AS gb, u AS gu, d AS gd
              FROM pos s ASOF LEFT JOIN body b ON s.chrom = b.chrom AND s.pos <= b."end"
                         ASOF LEFT JOIN up u ON s.chrom = u.chrom AND s.pos > u."end"
                         ASOF LEFT JOIN down d ON s.chrom = d.chrom AND s.pos <= d.start)
        SELECT idx{values}, distance AS {q(name + '_distance')}
        FROM (SELECT idx, coalesce(d0, least(du, dd)) AS distance,
                     CASE WHEN d0 = 0 THEN gb WHEN du <= coalesce(dd, du) THEN gu ELSE gd END AS g FROM j)
        WHERE distance <= {int(layer['max_distance'])}"""


def count_sql(name, cols, parquet, layer):
    # Points in [pos - w, pos + w] other than the SNP's own position. SNPs and points meet in fixed bins (assay.BIN),
    # each SNP in every bin its window touches, so it is an equality join (numbering all 7.6M points cost ~10 s).
    w, b = int(layer["window"]), assay.BIN
    return f"""
        WITH s AS (SELECT idx, chrom, pos, unnest(range((pos - {w}) // {b}, (pos + {w}) // {b} + 1)) AS bin FROM pos),
        l AS (SELECT chrom, "end" AS p, "end" // {b} AS bin FROM read_parquet({lit(parquet)})),
        n AS (SELECT s.idx, count(*) AS n FROM s JOIN l ON s.chrom = l.chrom AND s.bin = l.bin
              WHERE abs(l.p - s.pos) <= {w} AND l.p <> s.pos GROUP BY 1)
        SELECT p.idx, coalesce(n.n, 0) AS {q(name)} FROM pos p LEFT JOIN n USING (idx)"""


def point_sql(name, cols, parquet, layer):
    # Exact position match. With input alleles, <layer>_alleles says how they compare with the layer's ref/alt, and the
    # ALT allele frequencies and count are turned to the input alt when they are swapped. A site with other alleles
    # (a different variant at the same position) is no hit: <layer> is false and every value NULL, alleles 'other'.
    fref, falt = "translate(s.ref, 'ACGT', 'TGCA')", "translate(s.alt, 'ACGT', 'TGCA')"
    match = f"""WHEN s.ref = l.ref AND (s.alt IS NULL OR s.alt = l.alt) THEN 'same'
                WHEN s.ref = l.alt AND (s.alt IS NULL OR s.alt = l.ref) THEN 'swapped'
                WHEN {fref} = l.ref AND (s.alt IS NULL OR {falt} = l.alt) THEN 'strand_flip'
                WHEN {fref} = l.alt AND (s.alt IS NULL OR {falt} = l.ref) THEN 'strand_flip_swapped'"""
    scores = layer.get("format") in ("variant_scores", "variant_score_set")

    def value(c):  # a set's values are stored as decimals (snpdata read_variant_score_set): read back as doubles
        return f"{q(c)}::DOUBLE" if layer.get("format") == "variant_score_set" and c.endswith(
            ("_score", "_effect", "_percentile", "_pvalue")) else q(c)

    def swapped(c):  # an ALT allele frequency (af, <population>_af) or count (ac, with an) in the input's alt allele;
        # a score layer's `effect` (signed, of the layer's alt allele; a set's <model>_effect) changes sign
        return (f"round(1 - {q(c)}, 6)" if c == "af" or c.endswith("_af") else
                f"{q('an')} - {q(c)}" if c == "ac" and "an" in cols else
                f"-{value(c)}" if c == "effect" or scores and c.endswith("_effect") else None)
    values = "".join(", CASE WHEN m = 'other' THEN NULL"
                     + (f" WHEN m IN ('swapped', 'strand_flip_swapped') THEN {swapped(c)}" if swapped(c) else "")
                     + f" ELSE {value(c)} END AS {q(name + '_' + c)}" for c in cols if c not in ("ref", "alt"))
    return f"""
        SELECT idx, found AND m IS DISTINCT FROM 'other' AS {q(name)}{values}, m AS {q(name + '_alleles')} FROM (
            SELECT s.idx, l."end" IS NOT NULL AS found, l.*,
                   CASE WHEN l."end" IS NULL OR s.ref IS NULL THEN NULL {match} ELSE 'other' END AS m
            FROM pos s LEFT JOIN read_parquet({lit(parquet)}) l ON s.chrom = l.chrom AND s.pos = l."end"
            QUALIFY row_number() OVER (PARTITION BY s.idx ORDER BY m = 'same' DESC, m = 'swapped' DESC,
                                       m = 'strand_flip' DESC, m = 'strand_flip_swapped' DESC, l.ref, l.alt) = 1)"""


def known_sql(catalog, window):
    # Nearest catalogue SNP within `window` bp. At its exact position, the effect allele in the input's alleles: on
    # the other strand when only its complement is one of them; the note says which input allele it is.
    tr = "translate(e, 'ACGT', 'TGCA')"
    return f"""
        WITH k AS (SELECT chrom, try_cast(pos AS BIGINT) AS pos, id, nullif(upper(trim(effect_allele)), '') AS e
                   FROM read_csv({lit(catalog)}, delim='\t', header=true, all_varchar=true, quote='')),
        n AS (SELECT s.idx, s.ref, s.alt, k.id, abs(k.pos - s.pos) AS dist, CASE WHEN k.pos = s.pos THEN k.e END AS e
              FROM pos s JOIN k ON s.chrom = k.chrom AND k.pos BETWEEN s.pos - {int(window)} AND s.pos + {int(window)}
              QUALIFY row_number() OVER (PARTITION BY s.idx ORDER BY dist, k.id) = 1)
        SELECT idx, id AS known_locus, dist AS known_locus_dist,
               CASE WHEN ref IS NOT NULL AND e NOT IN (ref, coalesce(alt, '')) AND {tr} IN (ref, alt) THEN {tr} ELSE e END
                   AS known_effect_allele,
               CASE WHEN e IS NULL OR ref IS NULL THEN NULL WHEN e = alt THEN 'alt' WHEN e = ref THEN 'ref'
                    WHEN {tr} = alt THEN 'alt, other strand' WHEN {tr} = ref THEN 'ref, other strand'
                    ELSE 'not one of the input alleles' END AS known_effect_note
        FROM n"""


def gene_sql(name, cols, parquet, gene_table):
    # Keyed by gene_id: values for the SNP's nearest gene.
    values = "".join(f", l.{q(c)} AS {q(name + '_' + c)}" for c in cols)
    return f"SELECT g.idx{values} FROM {gene_table} g LEFT JOIN read_parquet({lit(parquet)}) l ON g.gene_id = l.gene_id"


LAYER_SQL = {"interval": interval_sql, "nearest": nearest_sql, "count": count_sql, "point": point_sql}


def conversions(manifest):
    """{name: manifest liftover entry} of the release's tables that convert positions on another assembly to its own
    (I19: icsasg_v2, fsalsal1), each with its file, label and chromosome aliases."""
    out = {}
    for name, entry in (manifest.get("liftover") or {}).items():
        if entry and entry.get("file") and entry.get("direction", "from") == "from" and re.fullmatch(r"[a-z0-9_]+", name):
            out[name] = {"label": "ICSASG_v2" if name == "icsasg_v2" else name, **{k: v for k, v in entry.items() if v is not None}}
    return out


def genome_location(manifest):
    """$SNPSCORE_GENOME (a server's own copy of the release's genome) if set, unless the release's own genome file
    lies beside it under another name (another species' release on that server), else the release's genome file in
    $SNPSCORE_GENOME_DIR (salmo-snp's data folder, which may hold the genomes of several releases) when it is there,
    else the local path if the release's build machine had it and it is still there, else its URL (or None): as the
    file itself where the URL is salmobase's and this runs on its server (bbi.local), with its two indexes."""
    genome = manifest.get("genome")
    if not genome:
        return None
    name = genome.get("file") or (genome.get("url") or "").rsplit("/", 1)[-1]
    own = os.environ.get("SNPSCORE_GENOME")
    beside = Path(own).parent / name if own and name and Path(own).name != name else None  # another species' release
    if own and not (beside and all(Path(f"{beside}{ext}").exists() for ext in ("", ".fai", ".gzi"))):
        return own
    folder = str(beside.parent) if beside else os.environ.get("SNPSCORE_GENOME_DIR")
    here = Path(folder) / name if folder and name else None
    if here and all(Path(f"{here}{ext}").exists() for ext in ("", ".fai", ".gzi")):
        return str(here)
    if genome.get("path") and Path(genome["path"]).exists():
        return genome["path"]
    served = local(genome["url"])
    return served if all(Path(f"{served}{ext}").exists() for ext in (".fai", ".gzi")) else genome["url"]


def add_sequence_checks(con, location, write_dir, weights=None, public_af=None, total=None, sample=REMOTE_SAMPLE):
    """genome_base, ref_check (ok / swapped / strand_flip / mismatch / not_snp / not_checked), flank_gc and
    flank_repeat (soft-masked share) of the FLANK bases either side, then the assay columns (assay.py). Python only
    reads each SNP's window, in genome order so blocks are decompressed once; the rest is SQL. With a remote genome,
    lists of up to assay.REMOTE_MAX SNPs are read whole; longer ones get the reference check on `sample` SNPs
    and no assay check (not_checked). `total`: the whole list's SNPs, when table `pos` holds a part of it."""
    fasta, rules = Fasta(location), assay.rules(weights)
    remote = location.startswith("http")
    total = con.execute("SELECT count(*) FROM pos").fetchone()[0] if total is None else total
    full = not remote or total <= assay.REMOTE_MAX
    rows = "pos" if full else f"(SELECT * FROM pos ORDER BY hash(idx) LIMIT {int(sample)})"
    flank = int(rules["flank"])
    width = max(flank, FLANK)
    tmp = Path(write_dir) / f".sequence-{uuid.uuid4().hex}.tsv"
    try:
        windows = assay.iter_flanks(con, fasta, rows, width, public_af if full else None)
        with open(tmp, "w") as out:  # each window is written as it is read: nothing is kept per SNP in Python
            for idx, left, base, right, li, ri, pub in windows:
                f = left[len(left) - FLANK:] + right[:FLANK] if base else ""  # flank_gc and flank_repeat: FLANK bases
                lw, rw = left.rjust(width, "N")[width - flank:], right.ljust(width, "N")[:flank]  # the assay's flanks
                li, ri = li[width - flank:], ri[:flank]
                nv = sum(c.islower() for c in li + ri)
                out.write(f"{idx}\t{base}\t{f}\t{lw}\t{rw}\t{li}\t{ri}\t{nv}\t{pub or ''}\n")
        con.execute(f"""CREATE OR REPLACE TEMP TABLE windows AS SELECT * FROM read_csv({lit(tmp)}, delim='\t',
            header=false, auto_detect=false, quote='', columns={{'idx': 'BIGINT', 'base': 'VARCHAR', 'f': 'VARCHAR',
            'lw': 'VARCHAR', 'rw': 'VARCHAR', 'li': 'VARCHAR', 'ri': 'VARCHAR', 'nv': 'INTEGER', 'pub': 'VARCHAR'}})""")
    finally:
        tmp.unlink(missing_ok=True)
    flip = "translate({}, 'ACGT', 'TGCA')"
    con.execute(f"""CREATE OR REPLACE TABLE snps AS
        WITH q AS (SELECT idx, upper(base) AS genome_base,
                          round((length(f) - length(replace(replace(upper(f), 'G', ''), 'C', '')))
                                / nullif(length(regexp_replace(upper(f), '[^ACGT]', '', 'g')), 0), 3) AS flank_gc,
                          round(length(regexp_replace(f, '[^a-z]', '', 'g')) / nullif(length(f), 0), 3) AS flank_repeat
                   FROM windows)
        SELECT s.*, q.* EXCLUDE (idx),
               CASE WHEN q.genome_base IS NULL OR q.genome_base NOT IN ('A', 'C', 'G', 'T') OR p.ref IS NULL
                        THEN 'not_checked'
                    WHEN length(p.ref) <> 1 OR length(coalesce(p.alt, 'N')) <> 1 THEN 'not_snp'
                    WHEN p.ref = q.genome_base THEN 'ok' WHEN p.alt = q.genome_base THEN 'swapped'
                    WHEN q.genome_base IN ({flip.format('p.ref')}, {flip.format('p.alt')}) THEN 'strand_flip'
                    ELSE 'mismatch' END AS ref_check
        FROM snps s JOIN pos p USING (idx) LEFT JOIN q USING (idx)""")
    columns = [r[0] for r in con.execute("DESCRIBE snps").fetchall()]
    disabled = None if full else f"genome read remotely: lists over {assay.REMOTE_MAX:,} SNPs are not checked"
    windows = "(SELECT * FROM windows WHERE false)" if disabled else "windows"
    con.execute(f"CREATE OR REPLACE TABLE snps AS {assay.assay_sql('snps', windows, rules, columns, disabled)}")
    con.execute("DROP TABLE windows; DROP TABLE IF EXISTS _flank_snps")  # frees them before the output is written


def annotate(snps_path, release_dir, out_path, trait="all", sequence=True, progress=None, max_snps=None,
             threads=2, memory_limit="2GB", place_by_flank=False, lift_from=None, weights=None):
    """Write the annotated SNPs to out_path: Parquet if it ends in .parquet, CSV if .csv, otherwise TSV, and next to it
    <stem>.validation.json and <stem>.rejects.tsv. Adds the release's layers, the known-loci catalogue, the sequence
    checks and assay QC (if the release knows where the genome is and `sequence`) and the tier columns for the preset.
    `progress(stage)` is called with stage names. `place_by_flank` (I18): the input's positions are on another assembly,
    so its SNPs are placed by their flank sequences (read_snps). `lift_from` (I19: 'icsasg_v2', 'fsalsal1', a name in
    the manifest's liftover entries converting to this release): the positions are on that assembly, converted through
    the release's liftover_<name>.parquet. `weights`: the tier rules file (default: the rules in use,
    score.rules_file()), checked first; the validation report and a Parquet output's metadata name it with its sha256.
    Problems with the input raise InputError with a safe message."""
    path, release, out = Path(snps_path).resolve(), Path(release_dir).resolve(), Path(out_path).resolve()
    step = progress or (lambda stage: None)
    manifest = json.loads((release / "manifest.json").read_text())
    weights, described = scoring_rules(weights, trait)
    con = connect([path.parent, release], out.parent, threads, memory_limit)
    try:
        report = _annotate(con, path, release, out, manifest, weights, trait, sequence, step, max_snps, place_by_flank, lift_from,
                           described, chunk_size(memory_limit))
    except duckdb.Error as e:
        if os.environ.get("SNPSCORE_DEBUG"):
            raise
        raise InputError(user_message(e)) from None
    finally:
        con.close()
    if not report["snps_kept"]:
        raise InputError(no_snps_message(report, manifest))
    return Path(out_path)


def _annotate(con, path, release, out, manifest, weights, trait, sequence, step, max_snps, place_by_flank=False,
              lift_from=None, described=None, chunk=None):
    step("reading")
    known = manifest.get("chrom_sizes") or [r[0] for r in con.execute(" UNION ".join(
        f"SELECT DISTINCT chrom FROM read_parquet({lit(release / (l['name'] + '.parquet'))})"
        for l in manifest["layers"] if l["type"] == "interval")).fetchall()]
    alias, rsid_table = release / "alias.parquet", release / "rsid.parquet"
    flank_keys = release / "flank_keys.parquet"
    if place_by_flank and not flank_keys.exists():
        raise InputError("This release has no flank keys (flank_keys.parquet), so SNPs can't be placed by their flank sequence.")
    lift = None
    if lift_from:
        entry = conversions(manifest).get(lift_from)
        if place_by_flank or entry is None or not (release / entry["file"]).exists():
            raise InputError(f"This release can't convert positions from {lift_from}." if not place_by_flank else
                             "Choose either placing by flank sequence or converting positions, not both.")
        lift = {**entry, "file": release / entry["file"]}
    report = read_snps(con, path, known, alias if alias.exists() else None, max_snps,
                       rsid_table if rsid_table.exists() else None, flank_keys if place_by_flank else None, lift,
                       genome=genome_location(manifest) if place_by_flank else None, older=assembly_names(manifest)[1])
    stem = out.parent / out.stem
    if report["snps_kept"]:
        # The first SNP (idx) of each part, in input order: as many parts as `chunk` SNPs a part needs, of even size
        n, chunk = report["snps_kept"], int(chunk or chunk_size("2GB"))
        size = -(-n // -(-n // chunk))
        starts = [r[0] for r in con.execute(f"""SELECT idx FROM (SELECT idx, row_number() OVER (ORDER BY idx) AS n
                                                 FROM snps) WHERE (n - 1) % {size} = 0 ORDER BY idx""").fetchall()]
        options = output_options(out, described)
        if len(starts) == 1:
            _annotate_part(con, release, out, manifest, weights, trait, sequence, step, report)
            step("writing")
            write_in_order(con, out, options=options)
        else:  # a long list: annotated a part at a time, each written in input order, then joined in their order
            tag = uuid.uuid4().hex
            whole, parts = out.parent / f".{out.name}.{tag}.snps.parquet", []
            try:
                con.execute(f"COPY snps TO {lit(whole)} (FORMAT parquet)")
                con.execute("DROP TABLE snps")  # its memory goes to the parts
                budget = {"motif": motif.ANNOTATE_MAX}
                for k, first in enumerate(starts):
                    end = f" AND idx < {starts[k + 1]}" if k + 1 < len(starts) else ""
                    con.execute(f"CREATE OR REPLACE TABLE snps AS SELECT * FROM read_parquet({lit(whole)}) WHERE idx >= {first}{end}")
                    _annotate_part(con, release, out, manifest, weights, trait, sequence, step, report, len(starts), budget)
                    parts.append(out.parent / f".{out.name}.{tag}.part{k}.parquet")
                    write_in_order(con, parts[-1], options="FORMAT parquet")
                    con.execute("DROP TABLE snps")
                step("writing")
                con.execute(f"""COPY (SELECT * FROM read_parquet([{', '.join(lit(p) for p in parts)}], union_by_name=true))
                                TO {lit(out)} ({options or copy_format(out)})""")
            finally:
                for p in [whole, *parts]:
                    p.unlink(missing_ok=True)
    report["rules"] = described  # which rules made the tiers: their file, sha256 and the preset
    con.execute(f"COPY (SELECT * FROM rejects ORDER BY row) TO {lit(str(stem) + '.rejects.tsv')} (HEADER, DELIMITER '\t')")
    Path(str(stem) + ".validation.json").write_text(json.dumps(report, indent=2))
    return report


def _counted(report, key, counts, by_count=False):
    """Add `counts` ({value: n}) to report[key], a part at a time: the keys in order, or the most frequent first."""
    total = dict(report.get(key) or {})
    for k, n in counts.items():
        total[k] = total.get(k, 0) + n
    report[key] = dict(sorted(total.items(), key=(lambda kv: (-kv[1], str(kv[0]))) if by_count else (lambda kv: str(kv[0]))))


def _annotate_part(con, release, out, manifest, weights, trait, sequence, step, report, parts=1, budget=None):
    """Everything after reading, for the SNPs in table `snps` (the list, or a part of it): the layers, the known loci,
    the sequence checks, coding consequences and motifs, then the tiers; their counts are added to `report`. `parts`:
    how many parts the list has (a remote genome's sample of reference checks is shared out among them); `budget`:
    what is left of motif.ANNOTATE_MAX over the parts."""
    cols = [r[0] for r in con.execute("DESCRIBE snps").fetchall()]
    alleles = "ref" in cols and "alt" in cols
    allele_cols = "upper(ref) AS ref, upper(alt) AS alt" if alleles else "NULL::VARCHAR AS ref, NULL::VARCHAR AS alt"
    con.execute(f"CREATE OR REPLACE TABLE pos AS SELECT idx, chrom, pos, {allele_cols} FROM snps")

    step("layers")
    tables, gene_table = [], None
    for i, layer in enumerate(manifest["layers"]):
        name, cols_, parquet = layer["name"], layer["columns"], release / f"{layer['name']}.parquet"
        if layer["type"] in LAYER_SQL:
            sql = LAYER_SQL[layer["type"]](name, cols_, parquet, layer)
            if layer["type"] == "point" and not alleles:
                sql = f"SELECT * EXCLUDE ({q(name + '_alleles')}) FROM ({sql})"
        elif layer["type"] == "gene" and gene_table:
            sql = gene_sql(name, cols_, parquet, gene_table)
        else:
            continue  # 'features' layers are for the viewers, not annotated
        con.execute(f"CREATE OR REPLACE TABLE layer_{i} AS {sql}")
        tables.append(f"layer_{i}")
        if "gene_id" in [r[0] for r in con.execute(f"DESCRIBE layer_{i}").fetchall()]:
            gene_table = gene_table or f"(SELECT idx, gene_id FROM layer_{i})"
    catalog = manifest.get("catalog")
    if catalog and (release / catalog["file"]).exists():
        con.execute(f"CREATE OR REPLACE TABLE known_loci AS {known_sql(release / catalog['file'], catalog['window'])}")
        tables.append("known_loci")
    joins = "".join(f" LEFT JOIN {t} USING (idx)" for t in tables)
    con.execute(f"CREATE OR REPLACE TABLE snps AS SELECT * FROM snps{joins}")
    for t in tables:
        con.execute(f"DROP TABLE {t}")

    location, has_coding = genome_location(manifest) if sequence else None, False
    if location:
        step("sequence")
        report["ref_check_sampled"] = location.startswith("http") and report["snps_kept"] > assay.REMOTE_MAX
        point = next((l for l in manifest["layers"] if l["name"] == "public_af"), None)  # public sites with alleles
        try:
            add_sequence_checks(con, location, out.parent, weights, point and release / point["file"],
                                total=report["snps_kept"], sample=-(-REMOTE_SAMPLE // parts))
            _counted(report, "ref_check", dict(con.execute("SELECT ref_check, count(*) FROM snps GROUP BY 1").fetchall()))
            report["assembly"] = assembly_verdict(report["ref_check"], manifest)
            _counted(report, "assay", dict(con.execute("SELECT assay_status, count(*) FROM snps GROUP BY 1").fetchall()))
            _counted(report, "assay_reasons", assay.breakdown(
                con, "(SELECT assay_reasons FROM snps WHERE assay_status IN ('warn', 'fail'))"), by_count=True)
            models = next((l for l in manifest["layers"] if l.get("format") == "gff3_transcripts"), None)
            if models and (release / models["file"]).exists() and not report["ref_check_sampled"]:
                step("coding")  # table `coding` (idx, coding_*), joined below
                coding.consequences(con, location, release / models["file"], point and release / point["file"])
                has_coding = True
                for key, col in (("coding", "coding_consequence"), ("coding_notes", "coding_note")):
                    _counted(report, key, dict(con.execute(f"SELECT {col}, count(*) FROM coding WHERE {col} IS NOT NULL "
                                                           "GROUP BY 1").fetchall()), by_count=True)
            layer = next((l for l in manifest["layers"] if l.get("format") == "motif_effects"), None)
            if layer and (release / layer["meme"]).exists() and not location.startswith("http"):
                step("motifs")  # in-peak SNPs that the precomputed layer doesn't hold (not public sites)
                left = motif.ANNOTATE_MAX if budget is None else budget["motif"]
                found = motif.add_effects(con, location, release / layer["meme"], layer, limit=left)
                if budget is not None:
                    budget["motif"] = left - found["computed"]
                _counted(report, "motif", found)
        except OSError:  # remote genome unreachable: annotate without the sequence columns
            report["assembly"] = {"verdict": "not_checked", "checked": 0, "message": "The genome could not be read."}
    # A/T and C/G SNPs read the same on both strands, which some genotyping assays can't tell apart.
    ambiguous = ", upper(ref) || upper(alt) IN ('AT', 'TA', 'CG', 'GC') AS strand_ambiguous" if alleles else ""
    if ambiguous or has_coding:  # one rewrite of the whole table for both
        coding_cols = "".join(f", c.{c}" for c in coding.COLUMNS) if has_coding else ""
        con.execute(f"""CREATE OR REPLACE TABLE snps AS SELECT s.*{coding_cols}{ambiguous}
                        FROM snps s{' LEFT JOIN coding c USING (idx)' if has_coding else ''}""")
        con.execute("DROP TABLE IF EXISTS coding")
    if weights:
        step("scoring")
        columns = [r[0] for r in con.execute("DESCRIBE snps").fetchall()]
        synthetic = [l["name"] for l in manifest["layers"] if l.get("synthetic")]
        con.execute(f"CREATE OR REPLACE TABLE snps AS {scored('snps', weights, columns, trait, synthetic)}")


def copy_format(out):
    """COPY options by the output's suffix: Parquet, CSV, otherwise TSV."""
    return ("FORMAT parquet" if out.suffix == ".parquet" else "HEADER, DELIMITER ','" if out.suffix == ".csv"
            else "HEADER, DELIMITER '\t'")


def write_in_order(con, out, table="snps", key="idx", drop="idx", options=None):
    """COPY `table` without the `drop` columns to out in `key` order, with the COPY `options` (default: Parquet, CSV
    or TSV by out's suffix). A long table is sorted in key ranges of WRITE_PART into Parquet parts next to out, which
    are then copied in turn (DuckDB keeps the order of a file list): one ORDER BY over ~1.6M annotated SNPs runs out
    of memory at 2 GB (DuckDB 1.2.2)."""
    fmt = options or copy_format(out)
    n, top = con.execute(f"SELECT count(*), max({key}) FROM {table}").fetchone()
    if n <= WRITE_PART:
        con.execute(f"COPY (SELECT * EXCLUDE ({drop}) FROM {table} ORDER BY {key}) TO {lit(out)} ({fmt})")
        return
    parts = [out.parent / f".{out.name}.{uuid.uuid4().hex}.part{i}.parquet" for i in range(top // WRITE_PART + 1)]
    try:
        for i, part in enumerate(parts):
            con.execute(f"COPY (SELECT * EXCLUDE ({drop}) FROM {table} WHERE {key} >= {i * WRITE_PART} "
                        f"AND {key} < {(i + 1) * WRITE_PART} ORDER BY {key}) TO {lit(part)} (FORMAT parquet)")
        con.execute(f"COPY (SELECT * FROM read_parquet([{', '.join(lit(p) for p in parts)}])) TO {lit(out)} ({fmt})")
    finally:
        for part in parts:
            part.unlink(missing_ok=True)


def assembly_verdict(counts, manifest=None):
    """'ok', 'warning' (too many alleles disagree with the genome) or 'not_checked', with the shares behind it."""
    checked = sum(counts.get(k, 0) for k in ("ok", "swapped", "strand_flip", "mismatch"))
    if not checked:
        return {"verdict": "not_checked", "checked": 0}
    share = (counts.get("mismatch", 0) + counts.get("strand_flip", 0)) / checked
    verdict = {"verdict": "warning" if share > ASSEMBLY_WARNING else "ok", "checked": checked,
               "mismatch_or_flip_share": round(share, 3)}
    if share > ASSEMBLY_WARNING:
        assembly, older, _ = assembly_names(manifest or {})
        verdict["message"] = (f"{share:.0%} of the checked alleles don't match the {assembly} reference base: these look "
                              f"like {older} coordinates or alleles on the other strand.")
    return verdict
