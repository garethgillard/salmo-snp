"""The release build on the test fixture: the manifest, the known-loci catalogue, streaming the public VCFs without
genotypes, and parsing the AQUA-FAANG trackhub. Offline, except the release/dev check (SNPSCORE_DEV=1)."""
import gzip
import json
import re
from pathlib import Path

import duckdb
import pytest

from snpdata import build, trackhub
from snpscore import load_weights

DATA = Path(__file__).resolve().parent.parent
FIXTURE = DATA / "tests" / "fixture"


@pytest.fixture(scope="module")
def release(tmp_path_factory):
    return build(DATA / "layers.yaml", FIXTURE, tmp_path_factory.mktemp("release") / "test")


def test_catalogue_text_is_for_users():
    """Caveats and notes are shown to users as they are: no editorial instructions or to-dos."""
    catalog = list(__import__("csv").DictReader(open(DATA / "catalog" / "known_loci.tsv"), delimiter="\t"))
    for r in catalog:
        text = f"{r['caveat']} {r['note']}"
        assert not __import__("re").search(r"(?i)never show|do not show|\btodo\b|\bfixme\b|\btbd\b|\bask G\b|\bG to\b", text), r["id"]


def test_sites_only_drops_genotypes(tmp_path):
    """fetch streams the 504-fish VCF through sites_only: sample names and genotypes never reach the output."""
    from snpdata.build import fetch, sites_only
    src = tmp_path / "SYNTHETIC.vcf.gz"
    with gzip.open(src, "wt") as f:  # the last line has no newline
        f.write('##fileformat=VCFv4.2\n##INFO=<ID=AF,Number=A,Type=Float,Description="x">\n'
                '##INFO=<ID=DR2,Number=A,Type=Float,Description="x">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="x">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tfishA\tfishB\n"
                "25\t100\t.\tC\tT\t.\tPASS\tAF=0.25;DR2=0.9\tGT\t0|1\t0|0\n25\t200\trs1\tG\tA\t.\tPASS\tDR2=0.5;AF=0.5\tGT\t1|1\t0|0")
    out = tmp_path / "sites.vcf.gz"
    sites_only(src.as_uri(), out, ["AF"])
    lines = gzip.open(out, "rt").read().splitlines()
    assert [x for x in lines if not x.startswith("##")] == ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                                                         "25\t100\t.\tC\tT\t.\tPASS\tAF=0.25", "25\t200\trs1\tG\tA\t.\tPASS\tAF=0.5"]
    assert '##INFO=<ID=AF,Number=A,Type=Float,Description="x">' in lines
    assert not any(w in x for x in lines for w in ("fishA", "fishB", "GT", "DR2", "0|1"))
    sites_only(src.as_uri(), out, ["AC", "AN", "NS", "AF", "MAF"], count_gt=True)  # no usable AF: count the genotypes
    lines = gzip.open(out, "rt").read().splitlines()
    assert [x.split("\t")[7] for x in lines if not x.startswith("#")] == ["AC=1;AN=4;NS=2;AF=0.25;MAF=0.25",
                                                                        "AC=2;AN=4;NS=2;AF=0.5;MAF=0.5"]
    assert sum(x.startswith("##INFO=<ID=AF,") for x in lines) == 1  # the counted AF replaces the file's own
    assert not any(w in x for x in lines for w in ("fishA", "fishB", "0|1", "1|1"))
    layers = tmp_path / "layers.yaml"  # an input that isn't online: `local`, a path under --data, processed the same way
    layers.write_text("layers:\n- {name: x, file: x.sites.vcf.gz, local: ../SYNTHETIC.vcf.gz, "
                      "sites_only: [AC, AN, NS, AF, MAF], count_gt: true}\n")
    fetch(layers, tmp_path / "raw")
    fetched = gzip.open(tmp_path / "raw" / "x.sites.vcf.gz", "rt").read().splitlines()
    assert fetched[1] == "##snpdata=sites only (genotypes dropped) from ../SYNTHETIC.vcf.gz"  # not the builder's own path
    assert fetched[2:] == lines[2:]


def test_manifest(release):
    m = json.loads((release / "manifest.json").read_text())
    assert list(m["chrom_sizes"]) == ["1", "9", "21", "25", "26"]
    assert all(len(l["sha256"]) == 64 and l["synthetic"] is False for l in m["layers"])
    assert {"catalog.window", "molqtl.max_bf"} <= set(m["provisional"])
    # the rules live in snpscore; G settled the scoring blocks on 2026-11-26, the variant scores on 2026-12-08
    assert set(load_weights()["provisional"]) == {"summit", "assay", "design", "finemap", "priors"}
    layers = {l["name"]: l for l in m["layers"]}
    assert "Bertolotti" in layers["public_af"]["population"] and "European farmed" not in json.dumps(m)
    assert layers["molqtl"]["licence"].startswith("redistribution agreed") and len(layers["molqtl"]["urls"]) == 9
    assert m["rsid"]["rows"] > 0 and m["catalog"]["rows"] == 46
    assert m["duckdb_version"] == duckdb.__version__ and list(m["files"]) == ["tracks.yaml"]
    aliases = dict(duckdb.sql(f"SELECT alias, chrom FROM read_parquet('{release / 'alias.parquet'}')").fetchall())
    assert aliases["nc_059466.1"] == aliases["ssa25"] == aliases["chr25"] == aliases["hg993284"] == "25"


def test_pike_and_summit_layers(release):
    """The pike-aligned stretches as fetch writes them (covered(): a depth bigWig's stretches above 0, short gaps
    closed), and the ATAC summits: inside robust peaks only, one row per position, each with the signal, rank and
    condition of the highest-ranked summit within `window` bp."""
    from snpdata.build import covered

    class Depth:  # what covered() reads of a bigWig: chromosome sizes and (start, end, value) runs
        chroms = {"1": (0, 1000), "2": (1, 500)}

        def values(self, chrom, start, end):
            return {"1": [(0, 10, 0.0), (10, 20, 1.0), (20, 25, 0.0), (25, 40, 1.0), (40, 100, 0.0), (100, 120, 2.0)],
                    "2": [(5, 8, 1.0)]}[chrom]

    assert list(covered(Depth())) == [("1", 10, 20), ("1", 25, 40), ("1", 100, 120), ("2", 5, 8)]
    assert list(covered(Depth(), 5)) == [("1", 10, 40), ("1", 100, 120), ("2", 5, 8)]
    m = {l["name"]: l for l in json.loads((release / "manifest.json").read_text())["layers"]}
    assert (m["pike"]["type"], m["pike"]["max_gap"], m["pike"]["columns"]) == ("interval", 50, [])
    assert (m["summit"]["type"], m["summit"]["columns"], len(m["summit"]["urls"])) == ("nearest", ["signal", "rank", "condition"], 27)
    assert {"pike.max_gap", "summit.window", "summit.max_distance"} <= set(json.loads((release / "manifest.json").read_text())["provisional"])
    con = duckdb.connect()
    summit, peaks = f"read_parquet('{release / 'summit.parquet'}')", f"read_parquet('{release / 'chromatin.parquet'}')"
    n, positions, outside = con.execute(f"""
        SELECT count(*), count(DISTINCT (chrom, start)),
               count(*) FILTER (WHERE NOT EXISTS (SELECT 1 FROM {peaks} p WHERE p.chrom = s.chrom AND s.start >= p.start AND s."end" <= p."end"))
        FROM {summit} s""").fetchone()
    assert n == positions > 100 and outside == 0
    assert con.execute(f"SELECT min(rank) >= 0 AND max(rank) <= 1 AND min(signal) > 0 FROM {summit}").fetchone()[0]


def test_fetch_reads_salmobase_from_disk(tmp_path, monkeypatch):
    """Where SNPDATA_SALMOBASE names a copy of salmobase's datafiles folder (NMBU's Orion mounts it), fetch reads
    salmobase urls from it, processed as a download would be; a file the copy lacks still comes from its url."""
    from snpdata.build import fetch, on_disk
    copy = tmp_path / "datafiles"
    (copy / "datasets" / "x").mkdir(parents=True)
    (copy / "datasets" / "x" / "peaks.bed").write_text("1\t10\t20\n")
    url = "https://salmobase.org/datafiles/datasets/x/peaks.bed"
    (tmp_path / "layers.yaml").write_text(f"layers:\n  - {{name: x, type: interval, format: bed, file: peaks.bed, url: '{url}'}}\n")
    assert on_disk(url) == url  # without the variable, and for other hosts, the url stays
    monkeypatch.setenv("SNPDATA_SALMOBASE", str(copy))
    assert on_disk(url) == str(copy / "datasets" / "x" / "peaks.bed")
    assert on_disk(url.replace("peaks", "missing")) == url.replace("peaks", "missing") and on_disk("https://ftp.ensembl.org/a") == "https://ftp.ensembl.org/a"
    fetch(tmp_path / "layers.yaml", tmp_path / "raw")
    assert (tmp_path / "raw" / "peaks.bed").read_text() == "1\t10\t20\n"


def test_summits_reader(tmp_path):
    """Two conditions' peak files: summits within the window share the values of the highest-ranked one (rank = the
    share of the condition's peaks with a lower signal, the one outside the robust peaks counted too)."""
    from snpdata.build import read_summits
    peak = "1\t{}\t{}\tp\t0\t.\t{}\t1\t1\t10\n"  # the summit is 10 bases after the start
    (tmp_path / "a.narrowPeak").write_text(peak.format(90, 150, 5) + peak.format(190, 250, 10) + peak.format(990, 1050, 2))
    (tmp_path / "b.narrowPeak").write_text(peak.format(100, 160, 8) + peak.format(290, 350, 4))
    duckdb.sql(f"COPY (SELECT '1' AS chrom, 50 AS start, 400 AS \"end\") TO '{tmp_path / 'chromatin.parquet'}' (FORMAT parquet)")
    layer = {"files": [{"condition": "A"}, {"condition": "B"}], "within": "chromatin", "window": 25}
    sql = read_summits([tmp_path / "a.narrowPeak", tmp_path / "b.narrowPeak"], layer, tmp_path)
    assert duckdb.sql(f"SELECT * FROM ({sql}) ORDER BY start").fetchall() == [
        ("1", 100, 101, 8.0, 1.0, "B"), ("1", 110, 111, 8.0, 1.0, "B"), ("1", 200, 201, 10.0, 1.0, "A"), ("1", 300, 301, 4.0, 0.0, "B")]


@pytest.mark.dev
@pytest.mark.skipif(__import__("os").environ.get("SNPSCORE_DEV") != "1", reason="needs release/dev (SNPSCORE_DEV=1)")
def test_dev_release_push2():
    from snpscore import rsid
    dev = DATA / "release" / "dev"
    con = duckdb.connect()
    af = con.execute(f"SELECT af, aquafaang12_af FROM read_parquet('{dev / 'public_af.parquet'}') WHERE chrom = '25' AND \"end\" = 28996360").fetchone()
    assert af == (0.480159, 0.67)
    # The paper's significant features per tissue (BF < 0.1), counted back from the per-SNP lists
    counts = dict(con.execute(f"""SELECT f, count(*) FROM (SELECT regexp_extract(unnest(string_split(features, '; ')),
                                  '^([A-Za-z]+ [a-z]+) ', 1) AS f FROM read_parquet('{dev / 'molqtl.parquet'}')) GROUP BY 1""").fetchall())
    assert {k: counts[k] for k in ("Liver e", "Liver ca", "Brain e", "Brain ca")} == {"Liver e": 276, "Liver ca": 308,
                                                                                    "Brain e": 711, "Brain ca": 507}
    assert "Gill ca" not in counts
    assert con.execute(f"""SELECT count(*) FROM read_parquet('{dev / 'cm.parquet'}')
                           WHERE male_next < male OR female_next < female""").fetchone()[0] == 0
    assert rsid(dev, "rs863754587")["v2_pos"] == 28656101
    assert (dev / "demo" / "gwas_maturation_SYNTHETIC.tsv").exists()


TRACKDB = """track ATAC_bigWig
superTrack off
shortLabel bigWig

track ATAC_bigWig_AtlanticSalmon_ATAC_Gill_Mature_Male_R2_mLb_clN_bigWig
bigDataUrl ATAC/bigWig/AtlanticSalmon_ATAC_Gill_Mature_Male_R2.mLb.clN.bigWig
type bigWig
parent ATAC_bigWig


track RNA_bigWig_x
bigDataUrl RNA/bigWig/AtlanticSalmon_RNA_Liver_Immature_Female_R3.reverse.bigWig
type bigWig

track ChIP_bigWig_x
bigDataUrl ChIP/bigWig/AtlanticSalmon_ChIP-input_MidGastrulation_R1.bigWig
type bigWig

track ATAC_bam_x
bigDataUrl ATAC/bam/AtlanticSalmon_ATAC_Brain_Immature_Female_R1.mLb.clN.sorted.bam
type bam
"""


CHROMHMM = """chromatin_states/AtlanticSalmon/BodyMap/AtlanticSalmon_Brain_Immature_Female.bb
chromatin_states/AtlanticSalmon/DevMap/AtlanticSalmon_LateBlastulation.bb
"""


def test_parse_trackdb():
    gill, rna, chip = trackhub.parse_trackdb(TRACKDB, trackhub.HUB + "BodyMap/", "BodyMap")
    assert gill["id"] == "ATAC_Gill_Mature_Male_R2" and gill["chromatin_condition"] == "chromatin_Gill_Mature_Male"  # scored since v3
    assert (gill["tissue"], gill["maturity"], gill["sex"], gill["replicate"]) == ("Gill", "Mature", "Male", "R2")
    assert gill["url"] == trackhub.HUB + "BodyMap/ATAC/bigWig/AtlanticSalmon_ATAC_Gill_Mature_Male_R2.mLb.clN.bigWig"
    assert rna["strand"] == "-" and rna["chromatin_condition"] == "chromatin_Liver_Immature_Female"
    assert (chip["assay"], chip["tissue"], chip["stage"], chip["chromatin_condition"]) == (
        "Input", "Embryo", "MidGastrulation", "chromatin_MidGastrulation")
    brain, blast = trackhub.parse_bigbeds(CHROMHMM, "https://salmobase.org/datafiles/datasets/Aqua-Faang/")
    assert (brain["id"], brain["source"], brain["kind"], brain["chromatin_condition"]) == (
        "ChromHMM_Brain_Immature_Female", "BodyMap", "bigBed", "chromatin_Brain_Immature_Female")
    assert (blast["tissue"], blast["stage"]) == ("Embryo", "LateBlastulation")
    assert blast["url"] == "https://salmobase.org/datafiles/datasets/Aqua-Faang/" + CHROMHMM.split()[1]
    # the ImmunoMap (2026): head kidney after immune stimulation; the condition names the treatment, R is the fish
    imm, = trackhub.parse_trackdb("track a\ntype bigWig\nbigDataUrl ATAC/bigWig/AtlanticSalmon_ATAC_HeadKidney_invivo_polyIC"
                                  "_R4.mLb.clN.bigWig\n", trackhub.HUB + "ImmunoMap/", "ImmunoMap")
    assert (imm["id"], imm["tissue"], imm["maturity"], imm["sex"], imm["condition"], imm["chromatin_condition"]) == (
        "ATAC_HeadKidney_invivo_polyIC_R4", "HeadKidney", None, None, "HeadKidney_invivo_polyIC", "chromatin_HeadKidney_invivo_polyIC")
    gill, hk = trackhub.parse_bigbeds("chromatin_states/AtlanticSalmon/BodyMap/AtlanticSalmon_Gill_Mature_Male.bb\n"
                                      "chromatin_states/AtlanticSalmon/ImmunoMap/AtlanticSalmon_HeadKidney_invivo_pbs.bb",
                                      "https://salmobase.org/x/", with_states={"Brain_Immature_Female"})
    assert (gill["chromatin_condition"], hk["source"], hk["tissue"]) == (None, "ImmunoMap", "HeadKidney")
    # added(): what a release's registry lacks, for the portal's tracks_added.yaml
    new = {"generated": "2026-11-20", "hub": trackhub.HUB, "tracks": [imm], "chromhmm": [brain, gill], "peaks": []}
    extra = trackhub.added(new, {"generated": "2026-10-08", "tracks": [], "chromhmm": [brain]})
    assert [t["id"] for k in ("tracks", "chromhmm", "peaks") for t in extra[k]] == [imm["id"], gill["id"]]
    assert (extra["since"], extra["hosts"]) == ("2026-10-08", ["salmobase.org"])


def test_trout_hub(monkeypatch):
    """The trout hub's registry: its files start with RainbowTrout (from 2026-11-20 the state file list was read as
    salmon's and stopped the command), and its ImmunoMap folder (2026-11-25) has in vitro tracks too."""
    base = "https://salmobase.org/datafiles/datasets/Aqua-Faang/"
    bigwig = "track a\ntype bigWig\nbigDataUrl ATAC/bigWig/RainbowTrout_ATAC_{}_R1.mLb.clN.bigWig\n"
    files = {"chromatin_states/chromhmm_trout_files.txt": "chromatin_states/RainbowTrout/BodyMap/RainbowTrout_Brain_Immature_Female.bb\n"
                                                           "chromatin_states/RainbowTrout/ImmunoMap/RainbowTrout_HeadKidney_invivo_pbs.bb\n",
             "robust_ATAC_peaks/trout_files.txt": "robust_ATAC_peaks/annotated_peaks/RainbowTrout/ImmunoMap/RainbowTrout_ATAC_HeadKidney_invivo_pbs.bb\n",
             "trackhub/RainbowTrout/BodyMap/trackDb.txt": bigwig.format("Brain_Immature_Female"),
             "trackhub/RainbowTrout/DevMap/trackDb.txt": bigwig.format("LateBlastulation"),
             "trackhub/RainbowTrout/ImmunoMap/trackDb.txt": bigwig.format("HeadKidney_invivo_pbs") + "\n" + bigwig.format("HeadKidney_invitro_vibrio")}
    monkeypatch.setattr(trackhub.bbi, "read_all", lambda url: files[url.removeprefix(base)].encode())
    cfg = trackhub.from_trackhub(base + "trackhub/RainbowTrout/")
    assert [t["id"] for t in cfg["chromhmm"] + cfg["peaks"]] == [
        "ChromHMM_Brain_Immature_Female", "ChromHMM_HeadKidney_invivo_pbs", "Peaks_HeadKidney_invivo_pbs"]
    assert [(t["source"], t["condition"], t["chromatin_condition"]) for t in cfg["tracks"]] == [
        ("BodyMap", "Brain_Immature_Female", "chromatin_Brain_Immature_Female"), ("DevMap", "LateBlastulation", None),
        ("ImmunoMap", "HeadKidney_invivo_pbs", "chromatin_HeadKidney_invivo_pbs"), ("ImmunoMap", "HeadKidney_invitro_vibrio", None)]
    assert cfg["defaults"]["presets"]["all"][0] == "Brain_Immature_Female" and cfg["hosts"] == ["salmobase.org"]


def test_score_layer_not_published(release, tmp_path, monkeypatch, capsys):
    """A model's score file is another project's: where it is not published yet (404), fetch says so and goes on, and
    build leaves the layer out, as in a release made before the gill ChromBPNet scores existed."""
    import importlib
    import urllib.error

    import yaml
    build_module = importlib.import_module("snpdata.build")
    layer = {"name": "later", "type": "point", "format": "variant_scores", "file": "later.tsv.gz", "url": "https://example.org/later.tsv.gz"}
    (tmp_path / "layers.yaml").write_text(yaml.safe_dump({"layers": [layer, {**layer, "name": "other", "format": "bed", "file": "other.bed"}]}))

    def missing(url, target):
        raise urllib.error.HTTPError(url, 404, "Not Found", None, None)
    monkeypatch.setattr(build_module, "download", missing)
    with pytest.raises(urllib.error.HTTPError):  # any other input that is missing still stops fetch
        build_module.fetch(tmp_path / "layers.yaml", tmp_path / "raw")
    assert "later.tsv.gz is not published (404): build will leave the layer later out" in capsys.readouterr().out
    assert not list((tmp_path / "raw").iterdir())
    load = build_module.load_yaml
    monkeypatch.setattr(build_module, "load_yaml", lambda p: (lambda c: {**c, "layers": c["layers"] + [layer]} if "layers" in c else c)(load(p)))
    out = build(DATA / "layers.yaml", DATA / "tests" / "fixture", tmp_path / "without", reuse=release)
    names = [l["name"] for l in json.loads((out / "manifest.json").read_text())["layers"]]
    assert "later" not in names and "chrombpnet" in names and not (out / "later.parquet").exists()
    # one file of a layer of several models (G, 2026-12-07: the 14 ChromBPNet models as one layer) not published: the
    # same, for the whole layer
    models = {**layer, "name": "models", "format": "variant_score_set", "models": [{"key": "a"}, {"key": "b"}],
              "files": [{"model": "a", "file": "a.tsv.gz", "url": "https://example.org/a.tsv.gz"},
                        {"model": "b", "file": "b.tsv.gz", "url": "https://example.org/b.tsv.gz"}]}
    (tmp_path / "layers.yaml").write_text(yaml.safe_dump({"layers": [models]}))
    build_module.fetch(tmp_path / "layers.yaml", tmp_path / "raw")
    assert "a.tsv.gz is not published (404): build will leave the layer models out" in capsys.readouterr().out


def test_score_set_layer(release, tmp_path):
    """The 14 ChromBPNet models as one layer (G, 2026-12-07): one row per SNP, each model's values side by side, in the
    models' order, with whether the SNP lies in the model's own training peaks; the build stops when the models do not
    score the same SNPs."""
    import gzip

    import duckdb
    from snpdata.build import check_same_variants, read_variant_score_set
    ROWS = 731  # the fixture's rows, the same for every model (prep/make_fixture_chrombpnet.py)
    layer = next(x for x in json.loads((release / "manifest.json").read_text())["layers"] if x["name"] == "chrombpnet")
    keys = [m["key"] for m in layer["models"]]
    assert layer["format"] == "variant_score_set" and len(keys) == 14 and keys[:2] == ["brain", "ovary"] and layer["rows"] == ROWS
    assert layer["columns"][2:7] == ["brain_score", "brain_effect", "brain_percentile", "brain_pvalue", "brain_in_peak"]
    con = duckdb.connect()
    t = {c: ty for c, ty, *_ in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{release / layer['file']}')").fetchall()}
    assert (t["gill_score"], t["gill_percentile"], t["gill_pvalue"], t["gill_in_peak"]) == ("DECIMAL(9,4)", "DECIMAL(9,5)", "FLOAT", "BOOLEAN")
    fixture = DATA / "tests" / "fixture" / "chrombpnet"
    first = (gzip.open(fixture / "chrombpnet_gill.tsv.gz", "rt").read().splitlines()[1]).split("\t")
    got = con.execute(f"""SELECT gill_score, gill_effect, gill_percentile, gill_pvalue FROM read_parquet('{release / layer['file']}')
                          WHERE chrom = ? AND "end" = ? AND ref = ? AND alt = ?""", first[:2] + first[2:4]).fetchall()[0]
    assert [float(x) for x in got[:3]] == [round(float(first[4]), 4), round(float(first[5]), 4), round(float(first[6]), 5)]
    assert abs(got[3] - float(first[7])) < 1e-6 * float(first[7])
    peaks = [l.split("\t")[:3] for l in gzip.open(fixture / "gill_training_peaks.narrowPeak.gz", "rt").read().splitlines()]
    inside = {(c, p) for c, p, flag in con.execute(f"SELECT chrom, \"end\", gill_in_peak FROM read_parquet('{release / layer['file']}')").fetchall() if flag}
    want = {(c, p) for c, p in con.execute(f"SELECT chrom, \"end\" FROM read_parquet('{release / layer['file']}')").fetchall()
            if any(pc.removeprefix("chr") == c and int(s) < p <= int(e) for pc, s, e in peaks)}
    assert inside == want and 0 < len(inside) < ROWS  # some in gill's own peaks, the others in other models' only
    # a model that scores one SNP fewer stops the build
    short = tmp_path / "short.tsv.gz"
    lines = gzip.open(fixture / "chrombpnet_brain.tsv.gz", "rt").read().splitlines()
    with gzip.open(short, "wt") as f:
        f.write("\n".join(lines[:-1]) + "\n")
    two = {"name": "two", "models": [{"key": "a"}, {"key": "b"}], "files": [{"model": "a", "file": "a"}, {"model": "b", "file": "b"}]}
    paths = [fixture / "chrombpnet_brain.tsv.gz", short]
    con.execute(f"CREATE TABLE layer AS {read_variant_score_set(paths, two)}")
    with pytest.raises(SystemExit, match=f"a scores {ROWS} variants, the 2 models together {ROWS - 1}"):
        check_same_variants(con, two, paths)


def test_fetch_again_when_salmobase_changed(tmp_path, monkeypatch, capsys):
    """salmobase's files change under the same address (the unified peaks: v3, v5, v6): fetch asks what the server has
    and downloads such a file again when it differs from what was fetched (G, 2026-11-25). Other hosts' files, named
    by their release, are fetched once."""
    import importlib

    import yaml
    b = importlib.import_module("snpdata.build")
    ours, theirs = b.SALMOBASE + "datasets/x/peaks.bed", "https://example.org/release-1/genes.bed"
    (tmp_path / "layers.yaml").write_text(yaml.safe_dump({"layers": [
        {"name": "peaks", "type": "interval", "format": "bed", "file": "peaks.bed", "url": ours},
        {"name": "genes", "type": "interval", "format": "bed", "file": "genes.bed", "url": theirs}]}))
    served, asked, state = {ours: b"v5\n", theirs: b"genes\n"}, [], {"size": 3, "modified": "Mon, 23 Nov 2026"}

    def download(url, target):
        asked.append(url)
        Path(target).write_bytes(served[url])
    monkeypatch.setattr(b, "download", download)
    monkeypatch.setattr(b, "published", lambda location: dict(state))
    raw = tmp_path / "raw"
    b.fetch(tmp_path / "layers.yaml", raw)
    b.fetch(tmp_path / "layers.yaml", raw)  # nothing changed: nothing fetched
    assert asked == [ours, theirs] and json.loads((raw / b.FETCHED).read_text()) == {"peaks.bed": state}
    served[ours], state = b"v6\n", {"size": 3, "modified": "Wed, 25 Nov 2026"}  # the same size, a newer file
    b.fetch(tmp_path / "layers.yaml", raw)
    assert asked == [ours, theirs, ours] and (raw / "peaks.bed").read_bytes() == b"v6\n"
    assert f"{ours} has changed on salmobase: fetching it again" in capsys.readouterr().out
    (raw / b.FETCHED).unlink()  # a folder from before fetch kept this record: another size is another file
    (raw / "peaks.bed").write_bytes(b"an older version\n")
    b.fetch(tmp_path / "layers.yaml", raw)
    assert asked == [ours, theirs, ours, ours] and (raw / "peaks.bed").read_bytes() == b"v6\n"
    monkeypatch.setattr(b, "published", lambda location: None)  # no network: what is here is kept
    b.fetch(tmp_path / "layers.yaml", raw)
    assert len(asked) == 4


def test_ncbi_transcripts(release):
    """RefSeq models on chromosomes 1-29 (accessions renamed through the alias table), exon and CDS parts only."""
    con = duckdb.connect()
    rows = con.execute(f"""SELECT DISTINCT chrom, part FROM read_parquet('{release / "transcripts_ncbi.parquet"}')""").fetchall()
    assert {c for c, _ in rows} == {"1", "9", "21", "25", "26"} and {p for _, p in rows} == {"exon", "CDS"}
    vgll3 = con.execute(f"""SELECT DISTINCT transcript_id, gene_id, strand FROM read_parquet('{release / "transcripts_ncbi.parquet"}')
                            WHERE gene_name = 'vgll3'""").fetchall()
    assert vgll3 == [("XM_014173901.2", "106586514", "+")]


def test_sha256sums(release):
    """SHA256SUMS lists every file of the release, as salmo-snp download fetches and checks them."""
    import hashlib
    sums = dict(reversed(line.split("  ", 1)) for line in (release / "SHA256SUMS").read_text().splitlines())
    files = {p.relative_to(release).as_posix() for p in release.rglob("*") if p.is_file() and p.name != "SHA256SUMS"}
    assert set(sums) == files and "manifest.json" in files and "catalog/known_loci.tsv" in files
    assert sums["manifest.json"] == hashlib.sha256((release / "manifest.json").read_bytes()).hexdigest()


def test_rainbow_trout_release(tmp_path, capsys, monkeypatch):
    """The second species (rainbow_trout/layers.yaml on tests/fixture/rainbow_trout): its own assembly, chromosomes (Y among
    them), conditions, catalogue and example list; frequencies pooled over the cohorts' site files; build --reuse."""
    out = build(DATA / "rainbow_trout" / "layers.yaml", DATA / "tests" / "fixture" / "rainbow_trout", tmp_path / "trout-test",
                memory="2GB", threads=2, temp=tmp_path / "spill")  # the limits a SLURM job gives the build
    m = json.loads((out / "manifest.json").read_text())
    assert (m["species"]["key"], m["assembly"], list(m["chrom_sizes"])) == ("rainbow_trout", "USDA_OmykA_1.1", ["28", "Y"])
    layers = {l["name"]: l for l in m["layers"]}
    conditions = [c for c in layers["chromatin"]["columns"] if c not in ("summary", "id")]  # 19 genome-wide; those with a peak here
    assert {"Brain_Mature_Male", "Liver_Immature_Female", "LateBlastulation"} <= set(conditions) and not any("Gonad" in c for c in conditions)
    assert {"HeadKidney_invivo_pbs", "HeadKidney_invivo_vibrio"} <= set(conditions)  # the ImmunoMap (unified peaks v6); no poly I:C states
    assert m["catalog"]["rows"] == 13 and [d["file"] for d in m["demo"]] == ["demo/known_loci.tsv", "demo/known_svs.tsv", "demo/svs_demo_SYNTHETIC.tsv",
                                                                                 "demo/public_50k.vcf"]
    assert layers["pike"]["rows"] > 0 and layers["summit"]["rows"] > 0 and len(layers["summit"]["urls"]) == 18  # as for salmon;
    # 17 and head kidney after PBS: Vibrio has no merged-replicate peak file
    con = duckdb.connect()
    assert con.execute(f"SELECT count(*) FROM read_parquet('{out / 'summit.parquet'}') WHERE condition = 'HeadKidney_invivo_pbs'").fetchall()[0][0] > 0
    capsys.readouterr()
    again = build(DATA / "rainbow_trout" / "layers.yaml", DATA / "tests" / "fixture" / "rainbow_trout", tmp_path / "again", reuse=out)
    reused = json.loads((again / "manifest.json").read_text())  # a rebuild that copies every unchanged layer
    said = capsys.readouterr().out  # one line per step, with its seconds: "chromatin: 34 rows, reused (0 s)"
    assert all(re.search(rf"^{l['name']}: {l['rows']} rows, reused \(\d+ s\)$", said, re.M) for l in m["layers"])
    assert [(l["name"], l["sha256"], l["rows"]) for l in reused["layers"]] == [(l["name"], l["sha256"], l["rows"]) for l in m["layers"]]
    assert reused["chrom_sizes"] == m["chrom_sizes"] and (again / "motif.meme").read_bytes() == (out / "motif.meme").read_bytes()
    # only from a release built by the same code: after a change to the build (or to the motif scoring) the layers it
    # made are computed again, and a release that lacks a layer's file gives nothing either
    import importlib
    b = importlib.import_module("snpdata.build")
    assert set(m["code"]) == {"build", "motif"} and reused["code"] == m["code"] == b.code_sha256()
    monkeypatch.setattr(b, "code_sha256", lambda: {**m["code"], "motif": "another"})
    build(DATA / "rainbow_trout" / "layers.yaml", DATA / "tests" / "fixture" / "rainbow_trout", tmp_path / "motif-changed", reuse=out)
    said = capsys.readouterr().out
    assert "chromatin: " in said and "reused" in said and not re.search(r"^motif: \d+ rows, reused", said, re.M)
    monkeypatch.setattr(b, "code_sha256", lambda: {**m["code"], "build": "another"})
    build(DATA / "rainbow_trout" / "layers.yaml", DATA / "tests" / "fixture" / "rainbow_trout", tmp_path / "build-changed", reuse=out)
    assert "reused" not in capsys.readouterr().out
    monkeypatch.undo()
    (again / "pike.parquet").unlink()
    build(DATA / "rainbow_trout" / "layers.yaml", DATA / "tests" / "fixture" / "rainbow_trout", tmp_path / "third", reuse=again)
    said = capsys.readouterr().out
    assert re.search(r"^pike: \d+ rows \(", said, re.M) and re.search(r"^chromatin: \d+ rows, reused", said, re.M)
    assert m["rsid"]["older"] == "Omyk_1.0" and m["rsid"]["rows"] > 0 and m["flank_keys"]["rows"] > 0
    con = duckdb.connect()
    files = [str(DATA / "tests" / "fixture" / "rainbow_trout" / s) for s in layers["public_af"]["source_file"].split(", ")]
    assert len(files) >= 2
    chrom, pos, ac, an, af, maf = con.execute(f"""SELECT chrom, "end", ac, an, af, maf FROM read_parquet('{out / 'public_af.parquet'}')
                                                  ORDER BY an DESC, "end" LIMIT 1""").fetchone()
    counts = [0, 0]
    for path in files:  # the same site in each cohort's file: AC and AN add up
        for line in gzip.open(path, "rt"):
            f = line.split("\t")
            if f[0] == chrom and not line.startswith("#") and int(f[1]) == pos:
                info = dict(kv.split("=") for kv in f[7].strip().split(";"))
                counts = [counts[0] + int(info["AC"]), counts[1] + int(info["AN"])]
    assert counts == [ac, an] and af == round(ac / an, 6) and maf == round(min(ac, an - ac) / an, 6) and maf >= 0.01
    assert con.execute(f"SELECT count(*) FROM read_parquet('{out / 'public_af.parquet'}') WHERE chrom NOT IN ('28', 'Y')").fetchone()[0] == 0
    aliases = dict(con.execute(f"SELECT alias, chrom FROM read_parquet('{out / 'alias.parquet'}')").fetchall())
    assert (aliases["omy28"], aliases["nc_048592.1"], aliases["chry"]) == ("28", "28", "Y")
    assert con.execute(f"SELECT ohnolog_chrom FROM read_parquet('{out / 'ss4r.parquet'}') WHERE gene_id = 'ENSOMYG00000036625'").fetchone() == ("8",)


def test_release_names():  # G, 2026-11-26: the species and the assembly in every release's name, alike for both
    from snpdata.build import release_name
    assert release_name(DATA / "layers.yaml", "2026-11-26") == "atlantic_salmon-Ssal_v3.1-2026-11-26"
    assert release_name(DATA / "rainbow_trout" / "layers.yaml") == "rainbow_trout-USDA_OmykA_1.1"


def test_cne_projection(tmp_path):  # G, 2026-11-26: the pike CNEs on the salmon genome, through the alignment
    from snpdata import cne
    (tmp_path / "cnes.txt").write_text("chromosome start end cne_id age\n"
                                       "LG01 52 57 U1 Teleostei\nLG01 60 70 U2 Neopterygii\nLG02 86 89 U3 Teleostei\n"
                                       "LG01 200 204 U4 Protacanthopterygii\nLG03 2 4 U5 Euteleostomi\n")
    maf = ["##maf version=1",
           "a", "s\tSsal_A.1\t100\t10\t+\t1000\tACGTACGTAC", "s\tEluc.LG01\t50\t10\t+\t500\tACGTACGTAC",  # plain
           "a", "s\tSsal_A.1\t110\t8\t+\t1000\tACGTAC--GT", "s\tEluc.LG01\t60\t8\t+\t500\tAC--ACGTGT",  # gaps either side
           "a", "s\tSsal_A.2\t0\t5\t+\t1000\tAAAAA", "s\tEluc.LG02\t10\t5\t-\t100\tAAAAA",  # pike on its minus strand
           "a", "s\tSsal_A.3\t0\t4\t+\t1000\tCCCC", "s\tEluc.LG01\t200\t4\t+\t500\tCCCC",  # two CNEs on one base: the older
           "s\tEluc.LG03\t0\t4\t+\t100\tCCCC",
           "a", "s\tOmyk_A.5\t0\t4\t+\t1000\tCCCC", "s\tEluc.LG01\t200\t4\t+\t500\tCCCC"]  # another reference: none
    with gzip.open(tmp_path / "ssa01_AB.maf.gz", "wt") as f:
        f.write("\n".join(maf) + "\n")
    made = cne.project(tmp_path / "cnes.txt", [str(tmp_path / "ssa01_AB.maf.gz")], tmp_path / "out.bed", "Ssal_A", workers=1)
    rows = [line.split("\t") for line in (tmp_path / "out.bed").read_text().splitlines()]
    assert rows == [["1", "102", "107", "U1", "Teleostei"], ["1", "110", "112", "U2", "Neopterygii"],
                    ["1", "114", "118", "U2", "Neopterygii"], ["2", "1", "4", "U3", "Teleostei"],
                    ["3", "0", "2", "U4", "Protacanthopterygii"], ["3", "2", "4", "U5", "Euteleostomi"]]
    assert made == {"runs": 6, "bases": 18, "ids": 5, "files": 1}
    assert cne.maf_locations({"maf": "x/ssa{n:02d}_AB.maf.gz", "files": 2}) == ["x/ssa01_AB.maf.gz", "x/ssa02_AB.maf.gz"]
