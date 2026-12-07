"""Cut the 14 ChromBPNet models' score files and training peaks (data/raw/chrombpnet/, as `snpdata fetch` puts them) into
tests/fixture/chrombpnet/: each model's rows for the SNPs the tests annotate (tests/fixture snps.vcf and snps.tsv, the
catalogue's known loci), inside the fixture's regions (make_fixture.sh), and every row in the Locus browser's test
window (chromosome 25, 28.8-29.1 Mb), the same rows for every model, as in the real files; and each model's training peaks within 2 kb of a kept row. Run in snpdata/ (by
prep/make_fixture.sh): python prep/make_fixture_chrombpnet.py [raw folder] [fixture folder]."""
import gzip
import sys
from pathlib import Path

import duckdb
import yaml

RAW = Path(sys.argv[1] if len(sys.argv) > 1 else "data/raw")
OUT = Path(sys.argv[2] if len(sys.argv) > 2 else "tests/fixture")
WINDOW = ("25", 28_800_000, 29_100_000)
REGIONS = [("21", 32e6, 34e6), ("25", 28.5e6, 29.5e6), ("26", 14e6, 16e6), ("1", 110e6, 111e6), ("9", 23e6, 25e6),
           ("26", 18.5e6, 19.5e6)]  # make_fixture.sh HIT
MARGIN = 2_000

layer = next(x for x in yaml.safe_load(Path("layers.yaml").read_text())["layers"] if x["name"] == "chrombpnet")
con = duckdb.connect()
wanted = [line.split("\t")[:2] for line in (OUT / "snps.vcf").read_text().splitlines() if not line.startswith("#")]
wanted += [line.split("\t")[:2] for line in (OUT / "snps.tsv").read_text().splitlines()[1:]]
wanted += [line.split("\t")[:2] for line in Path("catalog/known_loci.tsv").read_text().splitlines()[1:] if line.split("\t")[1]]
con.execute("CREATE TABLE want (chrom VARCHAR, pos BIGINT)")
con.executemany("INSERT INTO want VALUES (?, ?)", [(c, int(p)) for c, p in wanted if p.isdigit()
                                                     and any(c == rc and lo < int(p) <= hi for rc, lo, hi in REGIONS)])
keep = f"""(chrom = '{WINDOW[0]}' AND pos::BIGINT > {WINDOW[1]} AND pos::BIGINT <= {WINDOW[2]})
           OR (chrom, pos::BIGINT) IN (SELECT (chrom, pos) FROM want)"""
(OUT / "chrombpnet").mkdir(exist_ok=True)
for source in layer["files"]:
    raw, out = RAW / source["file"], OUT / source["file"]
    if source.get("kind") == "peaks":  # within MARGIN of a row kept for this model (the scores come first in `files`)
        scores = OUT / next(s["file"] for s in layer["files"] if s["model"] == source["model"] and s.get("kind") != "peaks")
        rows = con.execute(f"""SELECT p.* FROM read_csv('{raw}', delim='\t', header=false, all_varchar=true) p
            WHERE EXISTS (SELECT 1 FROM read_csv('{scores}', delim='\t', header=true, all_varchar=true) s
                          WHERE replace(p.column0, 'chr', '') = s.chrom AND p.column1::BIGINT < s.pos::BIGINT + {MARGIN}
                          AND p.column2::BIGINT > s.pos::BIGINT - {MARGIN})
            ORDER BY p.column0, p.column1::BIGINT, p.column2::BIGINT""").fetchall()
        text = "".join("\t".join(r) + "\n" for r in rows)
    else:
        rel = con.execute(f"""SELECT * FROM read_csv('{raw}', delim='\t', header=true, all_varchar=true) WHERE {keep}
                              ORDER BY chrom::INTEGER, pos::BIGINT, ref, alt""")  # the real files' order
        head = [d[0] for d in rel.description]  # the file's own column names, in its order
        text = "\t".join(head) + "\n" + "".join("\t".join(r) + "\n" for r in rel.fetchall())
    with gzip.GzipFile(out, "wb", mtime=0) as f:
        f.write(text.encode())
    print(f"{out}: {text.count(chr(10)) - (0 if source.get('kind') == 'peaks' else 1)} rows")
