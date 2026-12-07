"""Build a release: read every layer in layers.yaml, standardise it, write Parquet files + manifest.json,
plus the chromosome aliases, the known-loci catalogue, the portal's example inputs (demo/) and a copy of tracks.yaml.
A release holds data only: the tier rules (weights.yaml) belong to snpscore, so changing a weight needs no rebuild."""
from __future__ import annotations

import datetime
import gzip
import hashlib
import http.client
import itertools
import json
import os
import shutil
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import duckdb
import yaml

from snpscore import motif
from snpscore.bbi import BBIFile
from snpscore.formats import lit, q

GFF3 = ["chrom", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]

# Each reader returns SQL selecting chrom, start, end (BED coordinates) plus the layer's value columns.


def read_bed(path, layer):
    # `columns` names the fields after chrom, start, end; `keep` picks which go into the release (default: all).
    cols = layer.get("columns", [])
    keep = "".join(f", {q(c)}" for c in layer.get("keep", cols))
    return f"""SELECT chrom, start::BIGINT AS start, "end"::BIGINT AS "end"{keep}
               FROM read_csv({lit(path)}, header=false, names=[{', '.join(lit(c) for c in ["chrom", "start", "end"] + cols)}],
                             types={{'chrom': 'VARCHAR'}}, delim='\t')"""


def read_tsv(path, layer):
    # Header must include chrom, start, end (BED coordinates); `columns` picks what else to keep.
    extra = "".join(f", {q(c)}" for c in layer.get("columns", []))
    return f"""SELECT chrom, start::BIGINT AS start, "end"::BIGINT AS "end"{extra}
               FROM read_csv({lit(path)}, header=true, all_varchar=true, delim='\t')"""


def read_aquafaang_peaks(path, layer):
    # Column 4 lists "Condition:State" for each condition where the peak is called.
    # Pivot to one column per condition holding its state (NULL = no peak in that condition). v1 ends with a summary
    # label (the peak's state of most importance, never shown) and its colour; v3 (2026-11-18) has neither: summary NULL.
    return f"""SELECT * FROM (
        PIVOT (
            SELECT chrom, start, "end", summary, split_part(cs, ':', 1) AS condition, split_part(cs, ':', 2) AS state
            FROM (SELECT chrom, start::BIGINT AS start, "end"::BIGINT AS "end", summary,
                         unnest(string_split(states, ',')) AS cs
                  FROM read_csv({lit(path)}, header=false, all_varchar=true, delim='\t', null_padding=true,
                                names=['chrom', 'start', 'end', 'states', 'score', 'strand', 'summary']))
        ) ON condition USING first(state) GROUP BY chrom, start, "end", summary)"""


def read_gff3(path, layer):
    # Rows whose type is in `feature_types`. `fields` keeps GFF3 columns (e.g. type, strand); `attributes` maps column -> key.
    fields = "".join(f", {q(f)}" for f in layer.get("fields", []))
    attrs = "".join(f", url_decode(nullif(regexp_extract(attributes, '(?:^|;){key}=([^;]+)', 1), '')) AS {q(col)}"
                    for col, key in layer.get("attributes", {}).items())
    types = ", ".join(lit(t) for t in layer["feature_types"])
    return f"""SELECT chrom, start::BIGINT - 1 AS start, "end"::BIGINT AS "end"{fields}{attrs}
               FROM read_csv({lit(path)}, header=false, names={GFF3}, all_varchar=true, delim='\t', comment='#')
               WHERE type IN ({types})"""


def read_gff3_regions(path, layer):
    # One class per base from exons, CDS and UTRs: splice regions at internal exon ends, introns = rest of the transcript.
    return flatten(f"""
        WITH f AS (SELECT chrom, type, start::BIGINT - 1 AS start, "end"::BIGINT AS "end",
                          regexp_extract(attributes, 'Parent=transcript:([^;]+)', 1) AS tx
                   FROM read_csv({lit(path)}, header=false, names={GFF3}, all_varchar=true, delim='\t', comment='#')
                   WHERE type IN ('exon', 'CDS', 'five_prime_UTR', 'three_prime_UTR')),
        exons AS (SELECT *, row_number() OVER (PARTITION BY tx ORDER BY start) AS i, count(*) OVER (PARTITION BY tx) AS n
                  FROM f WHERE type = 'exon')
        SELECT chrom, start, "end", type AS class FROM f
        UNION ALL SELECT chrom, greatest(start - 8, 0), start + 3, 'splice_region' FROM exons WHERE i > 1
        UNION ALL SELECT chrom, "end" - 3, "end" + 8, 'splice_region' FROM exons WHERE i < n
        UNION ALL SELECT chrom, min(start), max("end"), 'intron' FROM exons GROUP BY chrom, tx""", layer["classes"])


def read_rna_counts(paths, layer):
    # Gene-level read counts (genes x samples, one file per tissue; sample names contain the tissue as 3rd field).
    # Counts per million per sample, then the mean per tissue: one row per gene, one column per tissue.
    return f"""PIVOT (
        SELECT gene_id, split_part(sample, '_', 3) AS tissue, round(avg(cpm), 2) AS cpm FROM (
            SELECT gene_id, sample, n * 1e6 / sum(n) OVER (PARTITION BY sample) AS cpm FROM (
                UNPIVOT (SELECT * EXCLUDE (gene_name) FROM read_csv({[str(p) for p in paths]}, delim='\t', header=true,
                                                                  union_by_name=true))
                ON COLUMNS(* EXCLUDE (gene_id)) INTO NAME sample VALUE n))
        GROUP BY ALL
    ) ON tissue USING first(cpm)"""


def read_vcf(path, layer):
    # Variant sites as 1-bp intervals; genotypes are ignored.
    return f"""SELECT DISTINCT chrom, pos::BIGINT - 1 AS start, pos::BIGINT AS "end"
               FROM read_csv({lit(path)}, header=false, names=['chrom', 'pos'], all_varchar=true, delim='\t', comment='#')"""


def read_gff3_transcripts(path, layer):
    # Exon, CDS and UTR rows of every transcript, with its gene, biotype and Ensembl_canonical tag: for drawing gene models.
    def attr(key):
        return f"regexp_extract(attributes, '(?:^|;){key}([^;]+)', 1)"
    return f"""
        WITH g AS (SELECT * FROM read_csv({lit(path)}, header=false, names={GFF3}, all_varchar=true, delim='\t', comment='#')),
        tx AS (SELECT {attr('ID=transcript:')} AS transcript_id, {attr('Parent=gene:')} AS gene_id,
                      nullif({attr('biotype=')}, '') AS biotype,
                      regexp_matches(attributes, '(?:^|;)tag=[^;]*Ensembl_canonical') AS canonical
               FROM g WHERE regexp_matches(attributes, '(?:^|;)ID=transcript:')),
        genes AS (SELECT {attr('ID=gene:')} AS gene_id, url_decode(nullif({attr('Name=')}, '')) AS gene_name
                  FROM g WHERE regexp_matches(attributes, '(?:^|;)ID=gene:'))
        SELECT g.chrom, g.start::BIGINT - 1 AS start, g."end"::BIGINT AS "end", tx.transcript_id, tx.gene_id,
               genes.gene_name, g.strand, g.type AS part, try_cast(g.phase AS INTEGER) AS phase, tx.canonical, tx.biotype
        FROM g JOIN tx ON {attr('Parent=transcript:')} = tx.transcript_id LEFT JOIN genes USING (gene_id)
        WHERE g.type IN ('exon', 'CDS', 'five_prime_UTR', 'three_prime_UTR')"""



def read_gff3_ncbi_transcripts(path, layer):
    # NCBI RefSeq models in the shape of read_gff3_transcripts: exon and CDS rows of every rna- feature (mRNA, lnc_RNA,
    # transcript, ...; NCBI writes no UTR rows), gene_id the NCBI GeneID, canonical = RefSeq Select. Chromosomes are RefSeq
    # accessions (NC_...), named 1-29 through the alias table; unplaced scaffolds are left out.
    def attr(key):
        return f"regexp_extract(attributes, '(?:^|;){key}([^;]+)', 1)"
    return f"""
        WITH g AS (SELECT * FROM read_csv({lit(path)}, header=false, names={GFF3}, all_varchar=true, delim='\t', comment='#')),
        tx AS (SELECT {attr('ID=rna-')} AS transcript_id, {attr('Parent=gene-')} AS gene_key, g.type AS biotype,
                      regexp_matches(attributes, '(?:^|;)tag=[^;]*RefSeq Select') AS canonical
               FROM g WHERE regexp_matches(attributes, '(?:^|;)ID=rna-')),
        genes AS (SELECT {attr('ID=gene-')} AS gene_key, regexp_extract(attributes, 'GeneID:([0-9]+)', 1) AS gene_id,
                         url_decode(nullif({attr('Name=')}, '')) AS gene_name
                  FROM g WHERE regexp_matches(attributes, '(?:^|;)ID=gene-'))
        SELECT a.chrom, g.start::BIGINT - 1 AS start, g."end"::BIGINT AS "end", tx.transcript_id, genes.gene_id,
               genes.gene_name, g.strand, g.type AS part, try_cast(g.phase AS INTEGER) AS phase, tx.canonical, tx.biotype
        FROM g JOIN chrom_alias a ON a.alias = lower(g.chrom) JOIN tx ON {attr('Parent=rna-')} = tx.transcript_id
             LEFT JOIN genes USING (gene_key)
        WHERE g.type IN ('exon', 'CDS')"""


def read_vcf_info(path, layer):
    # Variant sites (1-bp intervals) with ref, alt and numbers from INFO: `info` maps column -> INFO key (integers where
    # the VCF header says Type=Integer). With several `files`, the first gives the sites and each other adds its own
    # `info` columns where chrom, pos, ref and alt match. rename_chrom: true maps other chromosome names (ssa01,
    # HG993260.1, ...) to 1-29 through the alias table; id_as: <column> keeps the VCF ID (e.g. an array probe name).
    # pool: true (cohorts of one study, each with AC, AN and NS): the counts are summed per site and af and maf come
    # from the sums; biallelic SNPs on chromosomes only (a position with several alternative alleles is left out, and
    # so are unplaced scaffolds), with at least
    # min_an called alleles and a minor allele frequency of at least min_maf.
    def one(p, info):
        types = info_types(p)
        values = "".join(f", try_cast(regexp_extract(info, '(?:^|;){key}=([^;,]+)', 1) AS {types.get(key, 'DOUBLE')}) "
                         f"AS {q(col)}" for col, key in info.items())
        chrom = "coalesce(a.chrom, v.chrom)" if layer.get("rename_chrom") else "v.chrom"
        alias = "LEFT JOIN chrom_alias a ON a.alias = lower(v.chrom)" if layer.get("rename_chrom") else ""
        probe = f", nullif(id, '.') AS {q(layer['id_as'])}" if layer.get("id_as") else ""
        return f"""SELECT {chrom} AS chrom, pos::BIGINT - 1 AS start, pos::BIGINT AS "end", upper(ref) AS ref,
                          upper(alt) AS alt{probe}{values}
                   FROM read_csv({lit(p)}, header=false, all_varchar=true, delim='\t', comment='#', quote='',
                                 names=['chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'info']) v {alias}"""
    paths = path if isinstance(path, list) else [path]
    if layer.get("pool"):  # the files are cohorts of one study: allele counts summed per site, frequencies from the sums
        both = " UNION ALL ".join(f"SELECT chrom, start, \"end\", ref, alt, ac, an, ns FROM ({one(p, layer['info'])})" for p in paths)
        return f"""SELECT chrom, start, "end", ref, alt, round(ac / an, 6) AS af, round(least(ac, an - ac) / an, 6) AS maf, ac, an, ns
                   FROM (SELECT chrom, start, "end", ref, alt, sum(ac)::BIGINT AS ac, sum(an)::BIGINT AS an, sum(ns)::BIGINT AS ns
                         FROM ({both}) WHERE regexp_full_match(ref || alt, '[ACGT]{{2}}')
                               AND regexp_full_match(chrom, '[0-9]+|[A-Z]') GROUP BY ALL)
                   WHERE an >= {int(layer.get('min_an', 1))} AND least(ac, an - ac) / an >= {float(layer.get('min_maf', 0))}
                   QUALIFY count(*) OVER (PARTITION BY chrom, "end") = 1"""
    first, *others = [one(p, src.get("info", layer.get("info"))) for p, src in zip(paths, sources(layer))]
    return f"SELECT * FROM ({first})" + "".join(f' LEFT JOIN ({o}) USING (chrom, start, "end", ref, alt)' for o in others)


def info_types(path):
    """{INFO key: 'BIGINT'} for the Integer keys declared in a (gzipped) VCF's header."""
    types = {}
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as f:
        for line in f:
            if not line.startswith("##"):
                break
            if line.startswith("##INFO=<ID=") and "Type=Integer" in line:
                types[line[11:].split(",")[0]] = "BIGINT"
    return types


def read_nfrasqual(paths, layer):
    # nf-RASQUAL eigenMT tables, one per tissue and assay (files named nfrasqual_<Tissue>_<RNA|ATAC>.txt), one row per
    # feature (gene, or ATAC peak 'Interval_N:chrom:start:end:strand:length' in 1-based coordinates) with its lead SNP
    # (chrom_pos_ref_alt). Leads with BF (eigenMT-adjusted p) below max_bf, grouped per SNP. The FDR column is a copy of
    # pvalue, so it is not read; beta is RASQUAL's pi.
    files = "nfrasqual_([A-Za-z]+)_(RNA|ATAC)"
    return f"""
        WITH t AS (SELECT regexp_extract(filename, {lit(files)}, 1) AS tissue,
                          CASE regexp_extract(filename, {lit(files)}, 2) WHEN 'ATAC' THEN 'ca' ELSE 'e' END AS kind,
                          string_split(snps, '_') AS s, gene, try_cast(BF AS DOUBLE) AS bf, try_cast(beta AS DOUBLE) AS pi
                   FROM read_csv({[str(p) for p in paths]}, delim='\t', header=true, all_varchar=true, filename=true)),
        f AS (SELECT s[1] AS chrom, s[2]::BIGINT AS pos, upper(s[3]) AS ref, upper(s[4]) AS alt, tissue, kind, bf, pi,
                     CASE WHEN starts_with(gene, 'Interval_') THEN split_part(gene, ':', 2) || ':'
                          || (split_part(gene, ':', 3)::BIGINT - 1) || '-' || split_part(gene, ':', 4) ELSE gene END AS feature
              FROM t WHERE bf < {float(layer["max_bf"])})
        SELECT chrom, pos - 1 AS start, pos AS "end", ref, alt, count(*) AS n,
               array_to_string(list_sort(list_distinct(list(tissue))), ',') AS tissues,
               array_to_string(list_sort(list_distinct(list(kind))), ',') AS kinds, min(bf) AS best_bf,
               string_agg(tissue || ' ' || kind || ' ' || feature || ' (BF ' || printf('%.2g', bf) || ', pi '
                          || printf('%.2f', pi) || ')', '; ' ORDER BY bf, tissue, feature) AS features
        FROM f GROUP BY chrom, pos, ref, alt"""


def read_genetic_map(path, layer):
    # Space-separated markers with a header: chromosome column `chrom` (default chr), base-pair column `pos`, and the map
    # positions in `columns` (column -> header). Gives one interval per pair of consecutive markers on a chromosome, from
    # the first marker (start) to the next (end), with each value at both ends (<column>, <column>_next), plus a 1-bp
    # interval ending at the first marker: an `interpolate` interval layer. Past the last marker there is no interval.
    cols = layer["columns"]
    values = ", ".join(f"{q(h)}::DOUBLE AS {q(c)}" for c, h in cols.items())
    pairs = ", ".join(f"{q(c)}, lead({q(c)}) OVER w AS {q(c + '_next')}" for c in cols)
    first = ", ".join(f"arg_min({q(c)}, p), arg_min({q(c)}, p)" for c in cols)
    return f"""
        WITH m AS (SELECT {q(layer.get('chrom', 'chr'))} AS chrom, {q(layer.get('pos', 'pos'))}::BIGINT AS p, {values}
                   FROM read_csv({lit(path)}, delim=' ', header=true, all_varchar=true))
        SELECT * FROM (SELECT chrom, p AS start, lead(p) OVER w AS "end", {pairs}
                       FROM m WINDOW w AS (PARTITION BY chrom ORDER BY p)) WHERE "end" IS NOT NULL
        UNION ALL SELECT chrom, min(p) - 1, min(p), {first} FROM m GROUP BY chrom"""


def read_gene_tsv(path, layer):
    # One row per gene from a TSV with a header: `key` is the gene id column, `columns` maps column -> header.
    # Several values for a gene (e.g. one-to-many orthologs) are sorted and joined with commas.
    values = "".join(f", nullif(array_to_string(list_sort(list_distinct(list(nullif({q(h)}, '')))), ','), '') AS {q(c)}"
                     for c, h in layer["columns"].items())
    key = q(layer["key"])
    return f"""SELECT {key} AS gene_id{values} FROM read_csv({lit(path)}, delim='\t', header=true, all_varchar=true, quote='')
               WHERE {key} LIKE 'ENS%' GROUP BY 1"""


def read_ss4r(path, layer):
    # AQUA-FAANG salmon-trout clades (SalmonTroutOrthologs.tsv): a salmon gene's Ss4R duplicates are the other salmon genes
    # of its clade on the paired chromosome of its syntenic quartet ('((Omy03,Ssa25),(Omy22,Ssa21))': 25 <-> 21), or on
    # any other chromosome when the quartet is unknown. class: AORe or LORe (rediploidisation), from the clade or its neighbours.
    # `species` picks the table's rows: Ssal (the default; chromosomes Ssa01...) or Omyk (Omy01...).
    spc = layer.get("species", "Ssal")
    pre = spc[:3]
    return f"""
        WITH t AS (SELECT subOG AS og, geneID AS gene_id, ltrim(replace(chr, {lit(pre)}, ''), '0') AS chrom,
                          regexp_extract_all(coalesce(nullif(synteny, 'NA'), nullif(proxiSynteny, 'NA'), ''), {lit(pre + '0*([0-9]+)')}, 1) AS quartet,
                          CASE WHEN phylogeny IN ('AORe', 'LORe') THEN phylogeny
                               WHEN proxiPhylogeny IN ('AORe', 'LORe') THEN proxiPhylogeny END AS class
                   FROM read_csv({lit(path)}, delim='\t', header=true, all_varchar=true, quote='') WHERE spc = {lit(spc)})
        SELECT a.gene_id,
               nullif(array_to_string(list(b.gene_id ORDER BY b.chrom, b.gene_id) FILTER (WHERE b.gene_id IS NOT NULL), ','), '') AS ohnolog,
               nullif(array_to_string(list(b.chrom ORDER BY b.chrom, b.gene_id) FILTER (WHERE b.gene_id IS NOT NULL), ','), '') AS ohnolog_chrom,
               any_value(a.class) AS class
        FROM t a LEFT JOIN t b ON b.og = a.og AND b.chrom <> a.chrom
             AND (NOT list_contains(a.quartet, a.chrom) OR len(a.quartet) <> 2 OR list_contains(a.quartet, b.chrom))
        GROUP BY a.gene_id"""


def read_synteny(path):
    # salmobase synteny.tsv: one row per Ss4R block pair (chromosome_x, begin_x, end_x, chromosome_y, begin_y, end_y,
    # 1-based, begin may be above end). One row per block side: chrom, start, end (BED), partner (the other chromosome),
    # partner_start, partner_end, pairs (anchor gene pairs), aore and lore (their AORe and LORe counts).
    def side(a, b):
        return f"""SELECT chromosome_{a} AS chrom, least(begin_{a}, end_{a}) - 1 AS start, greatest(begin_{a}, end_{a}) AS "end",
                          chromosome_{b} AS partner, least(begin_{b}, end_{b}) - 1 AS partner_start,
                          greatest(begin_{b}, end_{b}) AS partner_end, number_of_anchorpoints AS pairs,
                          aore_count AS aore, lore_count AS lore FROM s"""
    types = {**{f"chromosome_{a}": "VARCHAR" for a in "xy"}, **{f"{k}_{a}": "BIGINT" for k in ("begin", "end") for a in "xy"},
             **{k: "INTEGER" for k in ("number_of_anchorpoints", "aore_count", "lore_count")}}
    return f"""WITH s AS (SELECT * FROM read_csv({lit(path)}, delim='\t', header=true, types={types}))
               {side('x', 'y')} UNION ALL {side('y', 'x')}"""


def read_bgee(paths):
    # Bgee processed RNA-seq values, one file per study (one row per library and gene; the anatomical entity name is
    # in double quotes). Per gene and entity: libraries, libraries called present, median TPM, studies. Grouped per
    # library first: DuckDB 2.0's count(DISTINCT) over these 48.7M rows spilled 210 GB to disk (same output as before).
    return f"""WITH r AS (SELECT "Gene ID" AS gene_id, trim("Anatomical entity name", '"') AS tissue, "Library ID" AS library,
                                "Detection flag" = 'present' AS present, TPM::DOUBLE AS tpm, "Experiment ID" AS study
                         FROM read_csv({[str(p) for p in paths]}, delim='\t', header=true, all_varchar=true, quote='')),
                    l AS (SELECT gene_id, tissue, library, bool_or(present) AS present, list(tpm) AS tpms,
                                 list(DISTINCT study) AS studies FROM r GROUP BY ALL)
               SELECT gene_id, tissue, count(*)::INTEGER AS libraries, count(*) FILTER (WHERE present)::INTEGER AS present,
                      list_median(flatten(list(tpms))) AS median_tpm,
                      length(list_distinct(flatten(list(studies))))::INTEGER AS studies
               FROM l GROUP BY 1, 2"""


def read_summits(paths, layer, out):
    # MACS2 narrowPeak files, one per condition (each `files` entry names its `condition`): the summit of every peak
    # (start + column 10) with its signal (column 7, the fold enrichment there) and rank, the share of that condition's
    # peaks with a lower signal (0 to 1), so that conditions of different library quality read alike. Kept: summits
    # inside the intervals of the built layer `within`. Summits of several conditions lie within a few bases of each
    # other, so each summit takes the signal, rank and condition of the highest-ranked one within `window` bp of it;
    # one row per position.
    one = " UNION ALL ".join(f"""
        SELECT {lit(s['condition'])} AS condition, chrom, start + summit AS pos, signal, percent_rank() OVER (ORDER BY signal) AS rank
        FROM read_csv({lit(path)}, header=false, delim='\t', types={{'chrom': 'VARCHAR'}},
                      names=['chrom', 'start', 'end', 'name', 'score', 'strand', 'signal', 'p', 'q', 'summit'])"""
                             for path, s in zip(paths, layer["files"]))
    w = int(layer["window"])
    return f"""
        WITH s AS (SELECT a.* FROM ({one}) a ASOF JOIN read_parquet({lit(out / (layer['within'] + '.parquet'))}) p
                   ON a.chrom = p.chrom AND a.pos >= p.start WHERE a.pos < p."end"),
        best AS (SELECT chrom, pos, arg_max({{'signal': signal, 'rank': rank, 'condition': condition}}, (rank, signal, condition))
                                    OVER (PARTITION BY chrom ORDER BY pos RANGE BETWEEN {w} PRECEDING AND {w} FOLLOWING) AS b FROM s)
        SELECT chrom, pos AS start, pos + 1 AS "end", any_value(b.signal) AS signal, round(any_value(b.rank), 3) AS rank,
               any_value(b.condition) AS condition
        FROM best GROUP BY chrom, pos"""


def read_variant_scores(path, layer):
    # Precomputed per-variant scores (ROADMAP I15: ChromBPNet allele effects, a CADD-like score): a tab-separated file,
    # optionally gzipped, with a header chrom, pos (1-based), ref, alt, score (higher = more effect). Two more columns
    # are read when the header names them:
    #   percentile  the score's rank, 0 to 1, in the model's own reference set (ChromBPNet: 100,000 random public
    #               SNPs), so it reads the same whichever variants were scored. Without it, the share of the scored
    #               set with a lower score (ties share one value);
    #   effect      the signed effect of the alt allele (ChromBPNet: log2 fold change of predicted accessibility, alt
    #               over ref). annotate turns it to the input's alt allele; the portal draws its direction.
    #   pvalue, jsd_pvalue  the empirical p-values of the score and of the JSD against the model's shuffled null
    #               (ChromBPNet: Marderstein, Kundu et al. 2025; DECISIONS #80-#82); the portal shows the first.
    # annotate gives <layer>_score, <layer>_percentile (and <layer>_effect, _pvalue, _jsd_pvalue), and <layer> false
    # (shown 'not scored') for a variant outside the set.
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt", encoding="utf-8") as f:
        head = f.readline().rstrip("\r\n").split("\t")
    percentile = "try_cast(percentile AS DOUBLE)" if "percentile" in head else "NULL::DOUBLE"
    extra = [c for c in ("effect", "pvalue", "jsd_pvalue") if c in head]
    return f"""
        SELECT chrom, pos - 1 AS start, pos AS "end", ref, alt, score,
               round(coalesce(percentile, percent_rank() OVER (ORDER BY score)), 4) AS percentile{"".join(", " + c for c in extra)}
        FROM (SELECT chrom, try_cast(pos AS BIGINT) AS pos, upper(ref) AS ref, upper(alt) AS alt,
                     try_cast(score AS DOUBLE) AS score, {percentile} AS percentile{"".join(f", try_cast({c} AS DOUBLE) AS {c}" for c in extra)}
              FROM read_csv({lit(path)}, delim='\t', header=true, all_varchar=true, quote=''))
        WHERE pos IS NOT NULL AND score IS NOT NULL"""


def read_variant_score_set(paths, layer):
    # Several models' precomputed scores of the same variants, side by side in one row per variant (G, 2026-12-07: the
    # 14 ChromBPNet models as one layer, `chrombpnet`): annotate then joins one table, where 14 layers took 10 s and
    # 2.1 GB for 1M SNPs at the portal's 2 GB, and this 1.5 s and 1 GB. `files` lists each model's score file (as
    # read_variant_scores reads them; `model` names it) and its training peaks (`kind: peaks`, narrowPeak, chromosomes
    # with or without 'chr'). Columns, for each of `models` in order: <key>_score, <key>_effect (4 decimals),
    # <key>_percentile (5, as in the files) and <key>_pvalue (float32; the files' jsd_pvalue stays in them), and
    # <key>_in_peak, whether the variant lies inside one of the model's own training peaks (start < pos <= end), where
    # its prediction means the most. Decimals take 216 MB for the 14 models' 1,581,477 SNPs where float32 took 327 MB
    # (G, 2026-12-07: about 0.25 GB); annotate reads them back as doubles. build() stops unless every model scores the
    # same variants.
    by = {(s["model"], s.get("kind", "scores")): str(p) for s, p in zip(layer["files"], paths)}
    keys = [m["key"] for m in layer["models"]]
    parts, peaks = [], []
    for k in keys:
        parts.append(f"""(SELECT chrom, try_cast(pos AS BIGINT) AS pos, upper(ref) AS ref, upper(alt) AS alt,
                         round(try_cast(score AS DOUBLE), 4)::DECIMAL(9,4) AS {k}_score,
                         round(try_cast(effect AS DOUBLE), 4)::DECIMAL(9,4) AS {k}_effect,
                         round(try_cast(percentile AS DOUBLE), 5)::DECIMAL(9,5) AS {k}_percentile,
                         try_cast(pvalue AS FLOAT) AS {k}_pvalue
                          FROM read_csv({lit(by[(k, 'scores')])}, delim='\t', header=true, all_varchar=true, quote=''))""")
        if (k, "peaks") in by:  # the model's peaks merged where they overlap, for an ASOF join by start
            peaks.append(f"""p_{k} AS (SELECT chrom, min(s) AS s, max(e) AS e FROM (
                SELECT *, sum(new) OVER (PARTITION BY chrom ORDER BY s, e) AS run FROM (
                  SELECT chrom, s, e, coalesce(s > max(e) OVER (PARTITION BY chrom ORDER BY s, e
                         ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING), true)::INT AS new FROM (
                    SELECT regexp_replace(column0, '^chr', '') AS chrom, column1::BIGINT AS s, column2::BIGINT AS e
                    FROM read_csv({lit(by[(k, 'peaks')])}, delim='\t', header=false, all_varchar=true, quote='')))) GROUP BY chrom, run)""")
    joined = parts[0] + "".join(f" JOIN {p} USING (chrom, pos, ref, alt)" for p in parts[1:])
    with_peaks = [k for k in keys if (k, "peaks") in by]  # each: the merged peak starting last before the variant
    in_peak = "".join(f", coalesce(x.pos <= a_{k}.e, false) AS {k}_in_peak" for k in with_peaks)
    asof = "".join(f" ASOF LEFT JOIN p_{k} a_{k} ON x.chrom = a_{k}.chrom AND x.pos > a_{k}.s" for k in with_peaks)
    cols = ", ".join(f"{k}_score, {k}_effect, {k}_percentile, {k}_pvalue" + (f", {k}_in_peak" if k in with_peaks else "")
                     for k in keys)
    return f"""{'WITH ' + ', '.join(peaks) if peaks else ''}
        SELECT chrom, pos - 1 AS start, pos AS "end", ref, alt, {cols} FROM (
            SELECT x.*{in_peak} FROM (SELECT * FROM {joined} WHERE pos IS NOT NULL) x{asof})"""


SCORE_FORMATS = ("variant_scores", "variant_score_set")  # a model's scores, from another project on its own schedule


def check_same_variants(con, layer, score_files):
    """Stop the build unless every model's score file has the variants of the joined layer, no more and no fewer."""
    rows = con.execute("SELECT count(*) FROM layer").fetchall()[0][0]
    for model, path in zip(layer["models"], score_files):
        n = con.execute(f"SELECT count(*) FROM read_csv({lit(str(path))}, delim='\t', header=true, all_varchar=true, quote='')").fetchall()[0][0]
        if n != rows:
            raise SystemExit(f"snpdata: {layer['name']}: {model['key']} scores {n:,} variants, the {len(score_files)} models "
                             f"together {rows:,}: every model must score the same variants")


SALMON = {"key": "atlantic_salmon", "name": "Atlantic salmon", "latin": "Salmo salar", "prefix": "ssa"}  # layers.yaml `species`


def release_name(layers_path, date=None):
    """A release's name (G, 2026-11-26: the species, Atlantic or rainbow, and the genome assembly in it, the same for
    salmon and trout): '<species key>-<assembly>-<date>', e.g. atlantic_salmon-Ssal_v3.1-2026-11-26 and
    rainbow_trout-USDA_OmykA_1.1-2026-11-26; without a date, the part before it."""
    cfg = load_yaml(layers_path)
    prefix = f"{(cfg.get('species') or SALMON)['key']}-{cfg['assembly']}"
    return f"{prefix}-{date}" if date else prefix

READERS = {"bed": read_bed, "tsv": read_tsv, "aquafaang_peaks": read_aquafaang_peaks, "gff3": read_gff3,
           "gff3_regions": read_gff3_regions, "vcf": read_vcf, "rna_counts": read_rna_counts,
           "gff3_transcripts": read_gff3_transcripts, "gff3_ncbi_transcripts": read_gff3_ncbi_transcripts, "vcf_info": read_vcf_info, "gene_tsv": read_gene_tsv,
           "nfrasqual": read_nfrasqual, "genetic_map": read_genetic_map, "ss4r": read_ss4r,
           "variant_scores": read_variant_scores, "variant_score_set": read_variant_score_set, "summits": read_summits}
POSITIONAL = ("interval", "nearest", "count", "point", "features")  # layer types with chrom, start, end
UNIQUE = {"point": ["chrom", "end", "ref", "alt"], "count": ["chrom", "end"], "gene": ["gene_id"]}  # annotate's join keys


def load_yaml(path):
    return yaml.safe_load(Path(path).read_text(encoding="utf-8"))


def sources(layer):
    """The (file, url) entries of a layer: its `files` list, or the layer itself."""
    return layer.get("files") or [layer]


def bgee_sources(bgee):
    """The (file, url) entries of the layers.yaml `bgee` block: <dir>/<name> for each of its `files`."""
    return [{"file": f"{bgee['dir']}/{name}", "url": bgee["url"] + name} for name in bgee["files"]] if bgee else []


def flatten(features, classes):
    """Overlapping (chrom, start, end, class) rows -> non-overlapping intervals; the first class in `classes` wins."""
    deltas = ", ".join(f"sum(d) FILTER (WHERE class = {lit(c)}) AS d{i}" for i, c in enumerate(classes))
    depths = ", ".join(f"sum(coalesce(d{i}, 0)) OVER w AS n{i}" for i in range(len(classes)))
    winner = " ".join(f"WHEN n{i} > 0 THEN {lit(c)}" for i, c in enumerate(classes))
    return f"""
        WITH feat AS ({features}),
        ev AS (SELECT chrom, start AS pos, class, 1 AS d FROM feat UNION ALL SELECT chrom, "end", class, -1 FROM feat),
        pts AS (SELECT chrom, pos, {deltas} FROM ev GROUP BY chrom, pos),
        seg AS (SELECT chrom, pos AS start, lead(pos) OVER w AS "end", CASE {winner} END AS class
                FROM (SELECT *, {depths} FROM pts WINDOW w AS (PARTITION BY chrom ORDER BY pos))
                WINDOW w AS (PARTITION BY chrom ORDER BY pos)),
        runs AS (SELECT *, sum(CASE WHEN start = prev_end AND class = prev_class THEN 0 ELSE 1 END) OVER w AS run
                 FROM (SELECT *, lag("end") OVER w AS prev_end, lag(class) OVER w AS prev_class
                       FROM seg WHERE class IS NOT NULL WINDOW w AS (PARTITION BY chrom ORDER BY start))
                 WINDOW w AS (PARTITION BY chrom ORDER BY start))
        SELECT chrom, min(start) AS start, max("end") AS "end", class FROM runs GROUP BY chrom, run, class"""


def raw_sources(cfg):
    """Every input layers.yaml names ({file, url, ...}): the layers' sources, the genome and its indexes, aliases,
    synteny, rs IDs and Bgee; what fetch puts in data/raw and publish --raw mirrors."""
    genome = cfg.get("genome")
    extra = [{"file": genome["file"] + ext, "url": genome["url"] + ext} for ext in (".fai", ".gzi", "")] if genome else []
    extra += [cfg[k] for k in ("aliases", "synteny") if cfg.get(k)]
    extra += cfg["rsid"]["files"] if cfg.get("rsid") else []
    extra += bgee_sources(cfg.get("bgee"))
    return [dict(s, format=layer["format"], layer=layer["name"]) if layer.get("format") in SCORE_FORMATS and "format" not in s
            else s for layer in cfg["layers"] for s in sources(layer)] + extra


SALMOBASE = "https://salmobase.org/datafiles/"


def on_disk(url):
    """`url`, or the path of the same file in a local copy of salmobase's datafiles folder (the environment variable
    SNPDATA_SALMOBASE, e.g. where NMBU's Orion mounts it) when it is there: fetch then reads it with no network."""
    root = os.environ.get("SNPDATA_SALMOBASE")
    path = Path(root, url[len(SALMOBASE):]) if root and url.startswith(SALMOBASE) else None
    return str(path) if path and path.is_file() else url


FETCHED = ".fetched.json"  # in the data folder: what salmobase had when each of its files was fetched


def published(location):
    """What a salmobase file is now, {size, modified}: the server's answer to a HEAD request, or the file itself in a
    local copy of its datafiles folder (on_disk). None when that can't be told (no network, no such file, an answer
    without either): fetch then keeps what it has."""
    try:
        if "://" not in location:
            st = os.stat(location)
            return {"size": st.st_size, "modified": int(st.st_mtime)}
        request = urllib.request.Request(location, method="HEAD", headers={"User-Agent": "snpdata (salmobase SNP portal build)"})
        with urllib.request.urlopen(request, timeout=60) as r:
            size, modified = r.headers.get("Content-Length"), r.headers.get("Last-Modified")
        return {"size": int(size) if size else None, "modified": modified} if size or modified else None
    except (OSError, ValueError):
        return None


def fetch(layers_yaml, data_dir, mirror=None):
    """Download every `url` in layers.yaml (layers, genome, aliases, rsid, synteny, bgee) that isn't in data_dir yet. A
    bigBed url with a .bed `file` is converted to BED, a bigWig url with a .bed `file` to the stretches it covers
    (covered()); a `query` is sent as ?query=... (Ensembl BioMart); a source with
    `sites_only` is streamed through sites_only(); one with `cnes` (the paper's pike CNEs at `url`) is projected onto
    the genome through the alignments that block names (cne.project()). With `mirror` (a URL or folder made by `snpdata publish --raw`), every
    file comes from <mirror>/raw/ instead, as published (already processed), checked against its SHA256SUMS. A source
    with `local` instead of `url` (an input that isn't online) is read from that path under data_dir, processed the same
    way; when it isn't there, fetch says so and goes on. So it does for a per-variant score file (format
    variant_scores) that is not published yet (404): build then leaves that layer out. A salmobase url is read from
    the disk instead where SNPDATA_SALMOBASE names a copy of its datafiles folder (on_disk()).
    salmobase's files change under the same address (the unified peaks: v3, v5, v6), so a file from there is fetched
    again when the server's copy has another size or date than when it was fetched (G, 2026-11-25; FETCHED keeps
    what it was). A file fetched before that record existed is fetched again when the server's has another size, if
    it is kept as downloaded; a converted one is taken as current."""
    data = Path(data_dir)
    data.mkdir(parents=True, exist_ok=True)
    cfg = load_yaml(layers_yaml)
    if mirror:
        return fetch_mirror(raw_sources(cfg), data, mirror)
    seen = json.loads((data / FETCHED).read_text()) if (data / FETCHED).exists() else {}

    def record(name, state):  # written at once: a fetch that stops later keeps what it learned
        seen[name] = state
        (data / FETCHED).write_text(json.dumps(seen, indent=1, sort_keys=True) + "\n")
    for layer in raw_sources(cfg):
        target = data / layer["file"]
        now = published(on_disk(layer["url"])) if str(layer.get("url", "")).startswith(SALMOBASE) else None
        if now and target.exists():
            was = seen.get(layer["file"])
            if was:
                changed = was != now
            else:  # fetched before the record existed: only a file kept as downloaded can be compared, by its size
                converted = (layer.get("sites_only") or layer.get("query")
                             or target.suffix == ".bed" and layer["url"].endswith((".bb", ".bw")))
                changed = not converted and now["size"] not in (None, target.stat().st_size)
            if changed:
                print(f"snpdata: {layer['url']} has changed on salmobase: fetching it again", flush=True)
                target.unlink()
            elif not was:
                record(layer["file"], now)  # the first look: taken as the file that is here
        if layer.get("local") and not target.exists() and not (data / layer["local"]).exists():
            print(f"snpdata: {target.name} needs {data / layer['local']} (not online: see layers.yaml); skipped", flush=True)
        elif (layer.get("url") or layer.get("local")) and not target.exists():
            url = str(data / layer["local"]) if layer.get("local") else on_disk(
                layer["url"] + ("?query=" + urllib.parse.quote(layer["query"]) if layer.get("query") else ""))
            print(f"{'reading ' + url if '://' not in url else 'downloading ' + layer['url']} -> {target}", flush=True)
            target.parent.mkdir(parents=True, exist_ok=True)
            part = target.with_name(target.name + ".part")
            if layer.get("sites_only"):  # its header names the source: the local name, else the url (also when read from disk)
                sites_only(url, part, layer["sites_only"], layer.get("count_gt", False), layer.get("snps_only", False),
                           layer.get("local") or layer["url"])
            elif layer.get("cnes"):  # pike CNEs projected through the salmon-trout-pike alignment (cne.py)
                from . import cne
                with tempfile.NamedTemporaryFile(suffix=".txt") as source:
                    download(url, Path(source.name))
                    spec = layer["cnes"]
                    made = cne.project(source.name, [on_disk(m) for m in cne.maf_locations(spec)], part,
                                       spec.get("reference", "Ssal_A"))
                print(f"snpdata: {target.name}: {made['runs']:,} runs, {made['bases']:,} bp, {made['ids']:,} CNEs", flush=True)
            elif url.endswith(".bb") and target.suffix == ".bed":
                with tempfile.NamedTemporaryFile(suffix=".bb") as bb:
                    download(url, Path(bb.name))
                    part.write_text("".join(f"{c}\t{s}\t{e}\t{rest}\n" for c, s, e, rest in BBIFile(bb.name).all_entries()))
            elif url.endswith(".bw") and target.suffix == ".bed":
                with tempfile.NamedTemporaryFile(suffix=".bw") as bw:
                    download(url, Path(bw.name))
                    with open(part, "w") as f:
                        f.writelines(f"{c}\t{s}\t{e}\n" for c, s, e in covered(BBIFile(bw.name), int(layer.get("max_gap", 0))))
            else:
                try:
                    download(url, part)
                except urllib.error.HTTPError as e:
                    if e.code != 404 or layer.get("format") not in SCORE_FORMATS:
                        raise
                    # a score file is another project's, published on its own schedule: the release is built without it
                    part.unlink(missing_ok=True)
                    print(f"snpdata: {layer['url']} is not published (404): build will leave the layer "
                          f"{layer.get('layer') or layer.get('name', target.name)} out", flush=True)
                    continue
                if layer.get("query") and part.read_bytes()[:11] == b"Query ERROR":  # BioMart answers 200 with its error
                    message = part.read_text()[:200]
                    part.unlink()
                    raise SystemExit(f"snpdata: {layer['url']} answered: {message}")
            part.rename(target)
            if now:
                record(layer["file"], now)


def covered(bw, max_gap=0):
    """(chrom, start, end) of the stretches of a bigWig with a value above 0 (an alignment depth track: the bases
    aligned to another genome), joined across gaps of at most max_gap bases. BED coordinates, in the file's order."""
    for chrom, (_, size) in bw.chroms.items():
        start = end = None
        for s, e, value in bw.values(chrom, 0, size):
            if value <= 0:
                continue
            if start is not None and s - end <= max_gap:
                end = e
                continue
            if start is not None:
                yield chrom, start, end
            start, end = s, e
        if start is not None:
            yield chrom, start, end


def fetch_mirror(sources_, data, mirror):
    """fetch() from a published raw/ folder (URL or path): each missing file, checked against raw/SHA256SUMS."""
    base, remote = str(mirror).rstrip("/") + "/raw/", "://" in str(mirror)
    text = urllib.request.urlopen(base + "SHA256SUMS", timeout=120).read() if remote else Path(base, "SHA256SUMS").read_bytes()
    sums = {name: digest for digest, name in (line.split("  ", 1) for line in text.decode().splitlines() if line.strip())}
    for name in dict.fromkeys(s["file"] for s in sources_):
        target = data / name
        if target.exists() or name not in sums:
            continue
        print(f"downloading {base}{name} -> {target}", flush=True)
        target.parent.mkdir(parents=True, exist_ok=True)
        part = target.with_name(target.name + ".part")
        (download if remote else shutil.copyfile)(base + name, part)
        if hashes([part])[1] != sums[name]:
            part.unlink()
            raise SystemExit(f"snpdata: {name} from the mirror does not match its sha256")
        part.rename(target)


def download(url, target):
    # Some hosts (bioRxiv) refuse urllib's default User-Agent.
    with Resuming(url) as r, open(target, "wb") as out:
        shutil.copyfileobj(r, out, 1 << 20)


class Resuming:
    """A URL as a readable stream that asks again from where it stopped when the connection drops (some hosts reset
    long downloads); a file:// URL or a path is opened as it is."""
    def __init__(self, url, tries=30):
        self.url, self.tries, self.at, self.r = str(url), tries, 0, None
        self.local = None if "://" in self.url and not self.url.startswith("file://") else open(self.url.replace("file://", ""), "rb")

    def _open(self):
        headers = {"User-Agent": "snpdata (salmobase SNP portal build)", **({"Range": f"bytes={self.at}-"} if self.at else {})}
        self.r = urllib.request.urlopen(urllib.request.Request(self.url, headers=headers), timeout=120)
        if self.at and self.r.status != 206:
            raise OSError(f"{self.url} can't be resumed (no byte ranges)")

    def read(self, n=-1):
        if self.local:
            return self.local.read(n)
        for attempt in range(self.tries):
            try:
                if self.r is None:
                    self._open()
                data = self.r.read(n)
                self.at += len(data)
                return data
            except (OSError, http.client.HTTPException) as e:
                if isinstance(e, urllib.error.HTTPError) and e.code in (404, 410, 416):
                    raise
                self.r = None
                time.sleep(min(30, 2 + attempt * 2))
        raise OSError(f"{self.url}: gave up after {self.tries} dropped connections")

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        (self.local or self.r) and (self.local or self.r).close()


GT_INFO = {b"AC": b"Integer", b"AN": b"Integer", b"NS": b"Integer", b"AF": b"Float", b"MAF": b"Float"}


def gt_counts(fmt, samples):
    """{AC, AN, NS, AF, MAF} of one biallelic site from its sample columns: ALT alleles, called alleles, samples with a
    call, ALT and minor allele frequency (None without calls)."""
    gts = samples if fmt == b"GT" else b"\t".join(x.split(b":", 1)[0] for x in samples.split(b"\t"))
    ac, an = gts.count(b"1"), gts.count(b"1") + gts.count(b"0")
    af = ac / an if an else None
    return {b"AC": ac, b"AN": an, b"NS": sum(b"." not in g for g in gts.split(b"\t")),
            b"AF": None if af is None else round(af, 6), b"MAF": None if af is None else round(min(af, 1 - af), 6)}


def sites_only(url, target, keys, count_gt=False, snps_only=False, name=None):
    """Stream a gzipped VCF from `url` into a gzipped sites-only VCF at `target`: the first 8 columns, with only the INFO
    `keys`, and no sample names. The genotype columns are dropped as the file streams in, so they never reach the disk.
    With count_gt, the AC, AN, NS, AF and MAF among `keys` are counted from the genotypes first (gt_counts), replacing
    any the file has: only these per-site numbers are kept. With snps_only, lines whose REF and ALT are not one base
    each (indels) are left out. `name` is what the header says it came from (default: the url; a local path's would
    be the builder's own)."""
    keys = {k.encode() for k in keys}
    counted = {k for k in GT_INFO if k in keys} if count_gt else set()
    with Resuming(url) as r, gzip.GzipFile(fileobj=r) as vcf, gzip.open(target, "wb", compresslevel=6) as out:
        out.write(b"##fileformat=VCFv4.2\n##snpdata=sites only (genotypes dropped) from " + (name or url).encode() + b"\n")
        rest, n = b"", 0
        while True:
            chunk = vcf.read(1 << 24)
            lines = (rest + chunk).split(b"\n")
            rest = lines.pop() if chunk else b""
            kept = []
            for line in lines:
                if line.startswith(b"##"):
                    key = line[11:].split(b",")[0]
                    if line.startswith(b"##INFO=<ID=") and key in keys and key not in counted:
                        kept.append(line)
                elif line.startswith(b"#"):
                    kept += [b"##INFO=<ID=%s,Number=1,Type=%s,Description=\"Counted from the genotypes by snpdata fetch\">"
                             % (k, GT_INFO[k]) for k in sorted(counted)]
                    kept.append(b"\t".join(line.split(b"\t", 8)[:8]))
                elif line:
                    f = line.split(b"\t", 9)
                    if snps_only and not (len(f[3]) == 1 and len(f[4]) == 1):
                        continue
                    info = [kv for kv in f[7].split(b";") if kv.split(b"=")[0] in keys - counted]
                    if counted and len(f) > 9:
                        info += [b"%s=%s" % (k, str(v).encode()) for k, v in gt_counts(f[8], f[9]).items()
                                 if k in counted and v is not None]
                    f[7] = b";".join(info) or b"."
                    kept.append(b"\t".join(f[:8]))
                    n += 1
            out.write(b"".join(x + b"\n" for x in kept))
            if not chunk:
                break
    print(f"  {n:,} sites kept", flush=True)


def hashes(paths):
    """(md5, sha256) of the concatenated files."""
    md5, sha = hashlib.md5(), hashlib.sha256()
    for path in paths:
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                md5.update(chunk)
                sha.update(chunk)
    return md5.hexdigest(), sha.hexdigest()


def code_sha256():
    """What a layer is computed with, as checksums of the source: {'build': this module, 'motif': snpscore's motif
    scoring and genome reader}. The manifest records it, and `build --reuse` copies a layer only from a release with
    the same (the package versions change too seldom to tell)."""
    def sha(*paths):
        return hashlib.sha256(b"".join(Path(p).read_bytes() for p in paths)).hexdigest()
    return {"build": sha(__file__), "motif": sha(motif.__file__, Path(motif.__file__).with_name("fasta.py"))}


def build(layers_yaml, data_dir, out_dir, reuse=None, memory=None, threads=None, temp=None):
    """Write every layer as Parquet, plus alias.parquet, rsid.parquet, catalog/known_loci.tsv, the track registry
    (tracks.yaml next to layers.yaml) and manifest.json, which records versions, hashes,
    chromosome sizes, provisional rules and where the genome is (local path if present, else its URL) for sequence
    checks. With `reuse` (an earlier release folder), a layer whose settings and input files are the same as that
    release's is copied from it instead of computed again, byte for byte (the motif layer only when the layers it is
    computed from were copied too): the next release after a change to the catalogue or to a few layers. Only from a
    release built by the same code (CODE), so a layer never keeps what an older reader made of its input. Each step's
    line says the seconds it took."""
    cfg = load_yaml(layers_yaml)
    here, data, out = Path(layers_yaml).parent, Path(data_dir), Path(out_dir)
    old = json.loads((Path(reuse) / "manifest.json").read_text()) if reuse else {}
    code = code_sha256()
    same_code = {k: (old.get("code") or {}).get(k) == v for k, v in code.items()}
    old_layers, copied = {x["name"]: x for x in old.get("layers", [])}, set()
    clock = [time.time()]

    def say(text):  # a step's line, with the seconds since the line before: the log shows where a build's time goes
        now = time.time()
        print(f"{text} ({now - clock[0]:.0f} s)", flush=True)
        clock[0] = now
    out.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    # On a shared machine (a SLURM job) DuckDB's defaults are the whole node's: `memory` (e.g. '32GB'), `threads` and a
    # `temp` folder to spill to keep the build inside what the job was given.
    if memory:
        con.execute(f"SET memory_limit = {lit(str(memory))}")
    if threads:
        con.execute(f"SET threads = {int(threads)}")
    if temp:
        Path(temp).mkdir(parents=True, exist_ok=True)
        con.execute(f"SET temp_directory = {lit(str(temp))}")
    from snpscore import package_version
    snpscore_version = package_version()  # motif scoring and file readers come from snpscore
    manifest = {
        "version": out.name,
        "assembly": cfg["assembly"],
        "species": cfg.get("species") or SALMON,
        "chromosomes": cfg["chromosomes"],
        "created": datetime.date.today().isoformat(),
        "snpscore_version": snpscore_version,
        "duckdb_version": duckdb.__version__,
        "code": code,
        "provisional": cfg.get("provisional", []),
        "layers": [],
    }
    prefix = manifest["species"].get("prefix", "ssa")  # ssa25, omy25: accepted as chromosome names
    genome = cfg.get("genome")
    if genome:
        local = (data / genome["file"]).resolve()
        manifest["genome"] = {"url": genome["url"], "file": genome["file"], "path": str(local) if local.exists() else None}
        if local.exists():  # salmo-snp download checks its copy against these
            manifest["genome"]["sha256"] = {ext or "fa.gz": hashes([Path(str(local) + ext)])[1]
                                            for ext in ("", ".fai", ".gzi") if Path(str(local) + ext).exists()}
    aliases = cfg.get("aliases")
    if aliases and (data / aliases["file"]).exists():  # for layers with rename_chrom
        con.execute(f"CREATE TABLE chrom_alias AS {alias_sql(data / aliases['file'], aliases.get('extra', []), prefix)}")
    ends = {}  # chrom -> largest end over the positional layers
    for layer in cfg["layers"]:
        paths = [data / s["file"] for s in sources(layer)]
        if layer["format"] in SCORE_FORMATS and not all(p.exists() for p in paths):
            # a model's scores come from another project (fetch says when they are not published): a release without them
            print(f"{layer['name']}: left out, {next(p for p in paths if not p.exists()).name} is not in {data}", flush=True)
            continue
        settings = {k: v for k, v in (dict(layer, meme="motif.meme") if layer["format"] == "motif_effects" else layer).items()
                    if k not in ("file", "files", "columns", "query", "info")}
        was = old_layers.get(layer["name"])
        needs = {layer[k] for k in ("sites", "within") if k in layer}  # the built layers this one is computed from
        if (was and same_code["build"] and (Path(reuse) / was["file"]).is_file()
                and all(was.get(k) == v for k, v in settings.items()) and was.get("source_sha256") == hashes(paths)[1]
                and was.get("info_settings", "") in ("", [s.get("info", layer.get("info")) for s in sources(layer)])
                and needs <= copied
                and (layer["format"] != "motif_effects" or same_code["motif"] and old.get("snpscore_version") == snpscore_version)):
            shutil.copyfile(Path(reuse) / was["file"], out / was["file"])
            if layer["format"] == "motif_effects":
                shutil.copyfile(Path(reuse) / "motif.meme", out / "motif.meme")
            if layer["type"] in POSITIONAL:
                for chrom, end in con.execute(f'SELECT chrom, max("end") FROM read_parquet({lit(out / was["file"])}) GROUP BY chrom').fetchall():
                    ends[chrom] = max(end, ends.get(chrom, 0))
            manifest["layers"].append(was)
            copied.add(layer["name"])
            say(f"{layer['name']}: {was['rows']} rows, reused")
            continue
        if layer["format"] == "motif_effects":  # computed from built layers and the genome; annotate reads the motifs
            shutil.copyfile(paths[0], out / "motif.meme")
            layer = dict(layer, meme="motif.meme")
            tmp = out / ".motif-effects.tsv"
            con.execute(f"CREATE OR REPLACE TABLE layer AS {motif.layer_sql(con, paths[0], layer, out, data / genome['file'], tmp)}")
            tmp.unlink()
        else:  # a reader of a layer computed `within` a built one also gets the release folder
            args = (paths if "files" in layer else paths[0], layer) + ((out,) if "within" in layer else ())
            con.execute(f"CREATE OR REPLACE TABLE layer AS {READERS[layer['format']](*args)}")
        if layer["type"] == "interval":
            check_no_overlap(con, layer["name"])
        if layer["format"] == "variant_score_set":  # every model scores the same variants, or the rows would not line up
            check_same_variants(con, layer, [p for s, p in zip(layer["files"], paths) if s.get("kind", "scores") == "scores"])
        if layer["type"] in UNIQUE:
            check_unique(con, layer["name"], UNIQUE[layer["type"]])
        positional = layer["type"] in POSITIONAL
        parquet = out / f"{layer['name']}.parquet"
        # In a full order (chrom, start, end, then every other column; gene_id first for the tables by gene): rows that
        # share a start come out the same way in every build, so an unchanged layer has the same bytes and checksum
        # (until 2026-11-25 `transcripts` differed between builds of the same input). zstd: about half the size of
        # the default for the 7.6M sites
        con.execute(f"COPY (SELECT * FROM layer ORDER BY ALL) TO {lit(parquet)} (FORMAT parquet, COMPRESSION zstd)")
        if positional:
            for chrom, end in con.execute('SELECT chrom, max("end") FROM layer GROUP BY chrom').fetchall():
                ends[chrom] = max(end, ends.get(chrom, 0))
        md5, sha256 = hashes(paths)
        manifest["layers"].append({
            **{k: v for k, v in layer.items() if k not in ("file", "files", "columns", "query", "info")},
            **({"urls": [s.get("url") for s in layer["files"]]} if "files" in layer else {}),
            "synthetic": bool(layer.get("synthetic", False)),
            "citation": layer.get("citation"),
            "source_file": ", ".join(s["file"] for s in sources(layer)),
            "md5": md5,
            "source_sha256": sha256,
            "info_settings": [s.get("info", layer.get("info")) for s in sources(layer)],  # with the settings: what `reuse` compares
            "file": parquet.name,
            "sha256": hashes([parquet])[1],
            "rows": con.execute("SELECT count(*) FROM layer").fetchone()[0],
            "columns": [r[0] for r in con.execute("DESCRIBE layer").fetchall()][3 if positional else 1:],
        })
        say(f"{layer['name']}: {manifest['layers'][-1]['rows']} rows")
    fai = data / (genome["file"] + ".fai") if genome else None
    manifest["chrom_sizes"] = chrom_sizes(fai, ends, cfg.get("chromosome_names"))

    aliases = cfg.get("aliases")
    if aliases and (data / aliases["file"]).exists():
        rows = build_aliases(con, data / aliases["file"], out / "alias.parquet", aliases.get("extra", []), prefix)
        manifest["alias"] = {"file": "alias.parquet", "rows": rows, "source_file": aliases["file"],
                             "url": aliases.get("url"), "sha256": hashes([out / "alias.parquet"])[1]}
    rsid = cfg.get("rsid")
    if rsid and all((data / s["file"]).exists() for s in rsid["files"]):
        paths = [data / s["file"] for s in rsid["files"]]
        manifest["rsid"] = {"file": "rsid.parquet", **build_rsid(con, *paths, out / "rsid.parquet", list(manifest["chrom_sizes"])),
                            **({"older": rsid["older"]} if rsid.get("older") else {}),
                            "source_file": ", ".join(s["file"] for s in rsid["files"]),
                            "urls": [s.get("url") for s in rsid["files"]], "citation": rsid.get("citation"),
                            "source_sha256": hashes(paths)[1], "sha256": hashes([out / "rsid.parquet"])[1]}
        say(f"rsid: {manifest['rsid']['rows']} rows")
    for name, spec in (cfg.get("liftover") or {}).items():
        for table, entry in build_liftover(con, name, spec, out, data).items():
            manifest.setdefault("liftover", {})[table] = entry
            say(f"liftover_{table}: {entry['blocks']} blocks")
    keys = cfg.get("flank_keys")
    if keys and genome and (data / genome["file"]).exists():
        manifest["flank_keys"] = build_flank_keys(con, keys, out, data / genome["file"])
        say(f"flank_keys: {manifest['flank_keys']['rows']} rows")
    for name, block, sql in (("synteny", cfg.get("synteny"), lambda b: read_synteny(data / b["file"])),
                             ("bgee", cfg.get("bgee"), lambda b: read_bgee([data / s["file"] for s in bgee_sources(b)]))):
        paths = [data / block["file"]] if name == "synteny" and block else [data / s["file"] for s in bgee_sources(block)]
        if not block or not all(p.exists() for p in paths):
            continue  # optional extras for the portal, never annotated
        target = out / f"{name}.parquet"
        con.execute(f"COPY ({sql(block)} ORDER BY 1, 2) TO {lit(target)} (FORMAT parquet, COMPRESSION zstd)")
        manifest[name] = {"file": target.name, "rows": con.execute(f"SELECT count(*) FROM read_parquet({lit(target)})").fetchone()[0],
                          "url": block.get("url"), "citation": block.get("citation"), "source_sha256": hashes(paths)[1],
                          "sha256": hashes([target])[1]}
        say(f"{name}: {manifest[name]['rows']} rows")
    catalog = cfg.get("catalog")
    if catalog and (here / catalog["file"]).exists():
        (out / "catalog").mkdir(exist_ok=True)
        target = out / "catalog" / Path(catalog["file"]).name
        shutil.copy(here / catalog["file"], target)
        manifest["catalog"] = {**catalog, "file": f"catalog/{target.name}", "sha256": hashes([target])[1],
                               "rows": sum(1 for line in target.read_text().splitlines()[1:] if line.strip())}
    demo = catalogue_examples(here / catalog["file"], Path(tempfile.mkdtemp())) if catalog and (here / catalog["file"]).exists() else []
    demo += [data / f for f in cfg.get("demo", []) if (data / f).is_file()]
    svs = cfg.get("demo_svs")  # a SYNTHETIC set of structural variants for the portal's SV tab, from the built gene layer
    if svs and (out / "gene.parquet").exists():
        demo.append(synthetic_svs(con, out / "gene.parquet", manifest["chrom_sizes"], Path(tempfile.mkdtemp()) / svs["file"],
                                  int(svs.get("n", 300))))
    sample = cfg.get("demo_sample")  # an example cut from a built point layer: an even sample of its sites, as a VCF
    if sample and (out / f"{sample['layer']}.parquet").exists():
        table = f"read_parquet({lit(out / (sample['layer'] + '.parquet'))})"
        every = max(1, con.execute(f"SELECT count(*) FROM {table}").fetchone()[0] // int(sample["n"]))
        target = Path(tempfile.mkdtemp()) / sample["file"]
        target.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        with open(target, "a") as f:
            f.writelines(f"{c}\t{p}\t.\t{r}\t{a}\t.\t.\tAF={af}\n" for c, p, r, a, af in con.execute(
                f"""SELECT chrom, "end", ref, alt, af FROM {table} WHERE hash(chrom, "end") % {every} = 0
                    ORDER BY try_cast(chrom AS INTEGER), chrom, "end" """).fetchall())
        demo.append(target)
    if demo:  # example inputs for the portal (SYNTHETIC ones say so in their name)
        (out / "demo").mkdir(exist_ok=True)
        for src in demo:
            shutil.copy(src, out / "demo" / src.name)
        manifest["demo"] = [{"file": f"demo/{src.name}", "sha256": hashes([src])[1], "synthetic": "SYNTHETIC" in src.name}
                            for src in demo]
    manifest["files"] = {}
    for name in ("tracks.yaml",):
        if (here / name).exists():
            shutil.copy(here / name, out / name)
            manifest["files"][name] = hashes([out / name])[1]
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))
    write_sums(out)
    return out


SV_TYPES = {"DEL": 0.55, "INS": 0.2, "DUP": 0.15, "INV": 0.1}  # synthetic_svs: shares of each type


def catalogue_examples(catalog, folder):
    """The portal's examples from the known-loci catalogue, in `folder`: known_loci.tsv (the rows with a position: the
    SNP example) and, when the catalogue has rows of type sv, known_svs.tsv (chrom, start, end, svtype, id, trait,
    locus: the SV example; start and end 1-based, as the catalogue gives them). Returns their paths."""
    import csv
    with open(catalog, newline="") as f:  # newline="": the csv module reads CRLF lines (a Windows checkout) too
        reader = csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t")
        rows, header = list(reader), reader.fieldnames
    out = [Path(folder) / "known_loci.tsv"]
    with open(out[0], "w", newline="") as f:
        writer = csv.DictWriter(f, header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(r for r in rows if (r.get("pos") or "").isdecimal())
    svs = [r for r in rows if r.get("type") == "sv" and (r.get("start") or "").isdecimal() and (r.get("end") or "").isdecimal()]
    if svs:
        out.append(Path(folder) / "known_svs.tsv")
        with open(out[1], "w") as f:
            f.write("chrom\tstart\tend\tsvtype\tid\ttrait\tlocus\n")
            f.writelines("\t".join(r.get(k) or "" for k in ("chrom", "start", "end", "svtype", "id", "trait", "locus")) + "\n" for r in svs)
    return out


def synthetic_svs(con, genes, chrom_sizes, target, n=300, seed=2026):
    """A SYNTHETIC example of n structural variants (the same file for the same release: a fixed seed): types in the
    SV_TYPES shares; sizes log-uniform within decades: half 50 bp to 1 kb, 30% to 10 kb, 15% to 100 kb, 5% to 1 Mb; half placed in or near a gene of
    the built gene layer (`genes`), half anywhere on the chromosomes. Insertions are points (start = end) with their
    inserted length in svlen. Returns the file (a table of chrom, start, end, svtype, svlen, id; 1-based)."""
    decades = [(1.7, 3), (3, 4), (4, 5), (5, 6)]  # 50 bp-1 kb, 1-10 kb, 10-100 kb, 100 kb-1 Mb: most SVs are short
    import random
    rng = random.Random(seed)
    sizes = {c: n for c, n in (chrom_sizes or {}).items() if n}
    near = con.execute(f'SELECT chrom, start, "end" FROM read_parquet({lit(genes)}) ORDER BY chrom, start, id').fetchall()
    near = [g for g in near if g[0] in sizes]
    rows = []
    for i in range(n):
        kind = rng.choices(list(SV_TYPES), weights=list(SV_TYPES.values()))[0]
        length = round(10 ** rng.uniform(*rng.choices(decades, weights=[50, 30, 15, 5])[0]))
        if near and i % 2 == 0:
            chrom, a, b = rng.choice(near)
            start = rng.randint(max(1, a - 5000), b + 5000)
        else:
            chrom = rng.choices(list(sizes), weights=list(sizes.values()))[0]
            start = rng.randint(1, sizes[chrom])
        span = 1 if kind == "INS" else min(length, sizes[chrom] - start + 1)
        rows.append((chrom, start, start + span - 1, kind, length if kind == "INS" else "", f"syn_sv_{i + 1:04d}"))
    rows.sort(key=lambda r: (int(r[0]) if r[0].isdigit() else 999, r[0], r[1]))
    Path(target).parent.mkdir(parents=True, exist_ok=True)
    with open(target, "w") as f:
        f.write("# SYNTHETIC structural variants, made by snpdata build (synthetic_svs): not real data\n"
                "chrom\tstart\tend\tsvtype\tsvlen\tid\n")
        f.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    return Path(target)


def publish(release_dir, site, layers_yaml=None, data_dir=None):
    """Lay out the folder that goes online (salmobase or any static web server): site/releases/<version>/ (the release
    without its pool/ cache, with SHA256SUMS), site/releases/latest.json, and with layers_yaml and data_dir also
    site/raw/ (every input file of data/raw that layers.yaml names, with SHA256SUMS: `snpdata fetch --mirror` rebuilds
    from it). Refuses a release that snpscore.release.check() finds damaged."""
    from snpscore.release import check
    release_dir, site = Path(release_dir), Path(site)
    problems = check(release_dir)
    if problems:
        raise SystemExit("snpdata: not publishing " + str(release_dir) + ":\n  " + "\n  ".join(problems))
    version = json.loads((release_dir / "manifest.json").read_text())["version"]
    target = site / "releases" / version
    shutil.copytree(release_dir, target, ignore=shutil.ignore_patterns("pool", "SHA256SUMS", ".*"), dirs_exist_ok=True)
    write_sums(target)
    (site / "releases" / "latest.json").write_text(json.dumps({"version": version}) + "\n")
    if layers_yaml:
        raw, data = site / "raw", Path(data_dir)
        raw.mkdir(parents=True, exist_ok=True)
        for name in dict.fromkeys(s["file"] for s in raw_sources(load_yaml(layers_yaml))):
            if (data / name).is_file() and not (raw / name).exists():
                (raw / name).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(data / name, raw / name)
        write_sums(raw)
    return target


def write_sums(out):
    """SHA256SUMS: one 'sha256  path' line per file of the release (what `salmo-snp download` fetches and checks). The
    pool/ folder is left out: it is a cache of the current weights that `snpscore pool` builds where the release is used."""
    files = sorted(p for p in Path(out).rglob("*") if p.is_file() and p.name != "SHA256SUMS"
                   and "pool" not in p.relative_to(out).parts[:1])
    Path(out, "SHA256SUMS").write_text("".join(f"{hashes([p])[1]}  {p.relative_to(out).as_posix()}\n" for p in files))


def chrom_sizes(fai, ends, names=None):
    """Length of each chromosome: the numbered ones (Ssal_v3.1 1-29; scaffolds have accession names), or those
    layers.yaml `chromosome_names` lists (USDA_OmykA_1.1: 1-28, 30-32 and Y), in that order: from the genome .fai,
    or the layers' largest end where that is larger or the .fai lacks the chromosome (as in the test fixture)."""
    sizes = dict(ends)
    if fai and fai.exists():
        for line in fai.read_text().splitlines():
            name, length = line.split("\t")[:2]
            sizes[name] = max(int(length), sizes.get(name, 0))
    if names:
        return {str(c): sizes[str(c)] for c in names if str(c) in sizes}
    return {c: sizes[c] for c in sorted(sizes, key=lambda c: int(c) if c.isdigit() else 0) if c.isdigit()}


def build_liftover(con, name, spec, out, data):
    """{name: manifest entry} of the conversion tables of one layers.yaml `liftover` entry (snpscore.liftover):
    liftover_<name>.parquet converts positions on assembly `label` to this release's; an alignment (paf: or chain:)
    also gives liftover_to_<name>.parquet, this release's positions on `label`. Blocks from EVA's pairs (from: rsid),
    a PAF of prep/align_assemblies.py (paf: <file>, its primary alignments with mapq >= min_mapq) or a UCSC chain
    (chain: <file>). Where two blocks overlap on the assembly converted from, neither is kept (that sequence aligns
    twice). names: <file> (accession, chrom) gives the chromosome names users may give for `label`."""
    from snpscore.liftover import blocks_from_rsid_sql, read_chain, read_paf
    label = spec.get("label", name)
    columns = "{'chrom': 'VARCHAR', 'start': 'BIGINT', 'end': 'BIGINT', 'to_chrom': 'VARCHAR', 'shift': 'BIGINT', 'strand': 'VARCHAR'}"

    def write(blocks, target):
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            tsv = Path(tmp) / "blocks.tsv"
            with open(tsv, "w") as f:
                f.writelines("\t".join(map(str, x)) + "\n" for x in blocks)
            con.execute(f"""COPY (SELECT * EXCLUDE (_prev_end, _next_start) FROM (
                                SELECT *, max("end") OVER (w ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS _prev_end,
                                       lead(start) OVER w AS _next_start  -- blocks sorted by start: the next overlaps first
                                FROM read_csv({lit(tsv)}, delim='\t', header=false, columns={columns}) WINDOW w AS (PARTITION BY chrom ORDER BY start))
                            WHERE coalesce(_prev_end <= start, true) AND coalesce("end" <= _next_start, true) ORDER BY chrom, start)
                            TO {lit(target)} (FORMAT parquet, COMPRESSION zstd)""")

    tables = {}
    if spec.get("paf") or spec.get("chain"):
        source = data / (spec.get("paf") or spec["chain"])
        if not source.exists():
            return {}
        if spec.get("paf"):
            mapq = int(spec.get("min_mapq", 0))
            write(read_paf(source, reverse=True, min_mapq=mapq), out / f"liftover_{name}.parquet")
            write(read_paf(source, min_mapq=mapq), out / f"liftover_to_{name}.parquet")
            tables = {name: "from", f"to_{name}": "to"}
        else:
            write(read_chain(source), out / f"liftover_{name}.parquet")
            tables = {name: "from"}
        how = f"{'PAF' if spec.get('paf') else 'chain'} {source.name}"
    else:
        if not (out / "rsid.parquet").exists():
            return {}
        con.execute(f"COPY ({blocks_from_rsid_sql(out / 'rsid.parquet')}) TO {lit(out / f'liftover_{name}.parquet')} "
                    "(FORMAT parquet, COMPRESSION zstd)")
        tables, how = {name: "from"}, "EVA rs IDs on both assemblies (rsid.parquet)"
    names = {}
    if spec.get("names") and (data / spec["names"]).exists():
        names = dict(line.split("\t")[:2] for line in (data / spec["names"]).read_text().splitlines()[1:] if "\t" in line)
    out_entries = {}
    for table, direction in tables.items():
        target = out / f"liftover_{table}.parquet"
        blocks, bp = con.execute(f'SELECT count(*), sum("end" - start) FROM read_parquet({lit(target)})').fetchall()[0]
        out_entries[table] = {"file": target.name, "label": label, "direction": direction, "blocks": blocks, "bp": int(bp or 0),
                              "source": how, "sha256": hashes([target])[1], **({"aliases": names} if names and direction == "from" else {})}
    return out_entries


def build_flank_keys(con, cfg, out, genome):
    """flank_keys.parquet (key, chrom, pos, canonical; snpscore.placement): the packed k bases either side of every site
    of the layers cfg['sites'] names (point layers already built in out), from the genome; keys at more than one site
    are left out, so a key places a SNP on one site."""
    from snpscore.fasta import Fasta
    from snpscore.placement import K, site_keys
    k = int(cfg.get("k", K))
    parts = [f"SELECT chrom, \"end\" AS pos FROM read_parquet({lit(out / (name + '.parquet'))})" for name in cfg["sites"]
             if (out / f"{name}.parquet").exists()]
    if not parts:
        return {"file": None, "rows": 0}
    sites = con.execute(f"SELECT DISTINCT chrom, pos FROM ({' UNION ALL '.join(parts)}) ORDER BY chrom, pos").fetchall()
    with tempfile.TemporaryDirectory() as tmp:
        tsv = Path(tmp) / "keys.tsv"
        written = site_keys(sites, Fasta(genome), tsv, k)
        target = out / "flank_keys.parquet"
        con.execute(f"""COPY (SELECT * FROM read_csv({lit(tsv)}, delim='\t', header=false,
                             columns={{'key': 'UBIGINT', 'chrom': 'VARCHAR', 'pos': 'BIGINT', 'canonical': 'BOOLEAN'}})
                         QUALIFY count(*) OVER (PARTITION BY key) = 1 ORDER BY key)
                         TO {lit(target)} (FORMAT parquet, COMPRESSION zstd)""")
    rows = con.execute(f"SELECT count(*) FROM read_parquet({lit(target)})").fetchone()[0]
    return {"file": target.name, "rows": rows, "k": k, "sites": cfg["sites"], "sites_read": len(sites),
            "ambiguous": written - rows, "sha256": hashes([target])[1]}


def build_aliases(con, path, target, extra=(), prefix="ssa"):
    """alias.parquet (alias, chrom, warning): alias_sql written out."""
    con.execute(f"COPY ({alias_sql(path, extra, prefix)}) TO {lit(target)} (FORMAT parquet)")
    return con.execute(f"SELECT count(*) FROM read_parquet({lit(target)})").fetchone()[0]


def alias_sql(path, extra=(), prefix="ssa"):
    """(alias, chrom, warning) from salmobase alias_filtered.txt (chrom, RefSeq, GenBank, ssaNN; no header), plus the
    accessions without version, chrN, chrNN, ssaN and ssaNN (`prefix`: omy for rainbow trout) for the numbered
    chromosomes, chrY for a Y, and the `extra` names ({alias, chrom, warning}) that annotate accepts with a warning.
    Aliases are lower case."""
    more = " ".join(f"UNION ALL SELECT lower({lit(e['alias'])}), {lit(e['chrom'])}, {lit(e['warning'])}" for e in extra)
    return f"""
        WITH a AS (SELECT * FROM read_csv({lit(path)}, header=false, delim='\t', all_varchar=true,
                                          names=['chrom', 'refseq', 'genbank', 'name'])),
        n AS (SELECT chrom FROM a WHERE regexp_matches(chrom, '^[0-9]+$'))
        SELECT DISTINCT ON (alias) alias, chrom, warning FROM (
            SELECT lower(unnest([chrom, refseq, genbank, name, regexp_replace(refseq, '\\.[0-9]+$', ''),
                                 regexp_replace(genbank, '\\.[0-9]+$', '')])) AS alias, chrom, NULL::VARCHAR AS warning FROM a
            UNION ALL SELECT unnest(['chr' || chrom, 'chr' || lpad(chrom, 2, '0'), {lit(prefix)} || chrom,
                                     {lit(prefix)} || lpad(chrom, 2, '0')]), chrom, NULL FROM n
            UNION ALL SELECT 'chr' || lower(chrom), chrom, NULL FROM a WHERE regexp_matches(chrom, '^[A-Z]$')
            {more})
        WHERE alias IS NOT NULL ORDER BY alias, warning NULLS FIRST, chrom"""


def build_rsid(con, v31, v2, target, chroms=None):
    """rsid.parquet from the EVA rs release VCFs on the release's assembly and an older one (Ssal_v3.1 and ICSASG_v2,
    CHROM ssa01-ssa29; USDA_OmykA_1.1 and Omyk_1.0, CHROM 1, 2, ...; sequences that are not chromosomes left out): rs
    (the number), chrom, pos, ref, alt on the release's assembly (the chromosomes `chroms` when given) and v2_chrom,
    v2_pos, v2_ref, v2_alt (NULL when the rs is not on exactly one line of the older assembly), sorted by rs. rs IDs on
    more than one line of the release's assembly are left out. Returns {rows, left_out}."""
    name_sql = "CASE WHEN regexp_full_match(chrom, '[A-Za-z]{3}[0-9]+') THEN ltrim(substr(chrom, 4), '0') ELSE chrom END"
    keep = {"v31": f"{name_sql} IN ({', '.join(lit(c) for c in chroms)})" if chroms else "regexp_full_match(chrom, 'ssa[0-9]+')",
            "v2": f"regexp_full_match({name_sql}, '[0-9]+|[A-Z]')"}
    for name, path in (("v31", v31), ("v2", v2)):
        with gzip.open(path, "rt") as f:  # the ICSASG_v2 header (115k contig lines) is too long for comment='#'
            skip = sum(1 for _ in itertools.takewhile(lambda line: line.startswith("#"), f))
        con.execute(f"""CREATE OR REPLACE TEMP TABLE {name} AS
            SELECT try_cast(substr(id, 3) AS BIGINT) AS rs, any_value({name_sql}) AS chrom,
                   any_value(pos) AS pos, any_value(ref) AS ref, any_value(alt) AS alt, count(*) AS lines
            FROM read_csv({lit(path)}, header=false, delim='\t', skip={skip}, quote='', auto_detect=false,
                          columns={{'chrom': 'VARCHAR', 'pos': 'BIGINT', 'id': 'VARCHAR', 'ref': 'VARCHAR',
                                   'alt': 'VARCHAR', 'qual': 'VARCHAR', 'filter': 'VARCHAR', 'info': 'VARCHAR'}})
            WHERE {keep[name]} AND regexp_full_match(id, 'rs[0-9]+') GROUP BY 1""")
    con.execute(f"""COPY (SELECT a.rs, a.chrom, a.pos, a.ref, a.alt, b.chrom AS v2_chrom, b.pos AS v2_pos, b.ref AS v2_ref,
                                 b.alt AS v2_alt
                          FROM v31 a LEFT JOIN v2 b ON a.rs = b.rs AND b.lines = 1
                          WHERE a.lines = 1 ORDER BY a.rs) TO {lit(target)} (FORMAT parquet, COMPRESSION zstd)""")
    rows, left_out = con.execute(f"""SELECT (SELECT count(*) FROM read_parquet({lit(target)})),
                                            (SELECT count(*) FROM v31 WHERE lines > 1)""").fetchone()
    con.execute("DROP TABLE v31; DROP TABLE v2")
    return {"rows": rows, "left_out": left_out}


def check_no_overlap(con, name):
    n = con.execute("""
        SELECT count(*) FROM (
            SELECT start, max("end") OVER (PARTITION BY chrom ORDER BY start
                                           ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS prev_end
            FROM layer) WHERE start < prev_end""").fetchone()[0]
    if n:
        raise ValueError(f"layer '{name}' has {n} overlapping intervals; merge them before building")


def check_unique(con, name, key):
    group = ", ".join(q(k) for k in key)
    n = con.execute(f"SELECT count(*) FROM (SELECT 1 FROM layer GROUP BY {group} HAVING count(*) > 1)").fetchone()[0]
    if n:
        raise ValueError(f"layer '{name}' repeats {n} keys ({', '.join(key)}); annotate joins on them, so remove duplicates")
