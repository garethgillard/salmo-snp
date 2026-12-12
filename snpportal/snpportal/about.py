"""The Help pages, generated from the current release (P5.4). One Help since 2026-11-28 (G: "Move all of the about
section into the help page ... Have a contents box for navigation"): every page has the contents box (contents, the
_help.html layout), in the order of HELP_PAGES. Getting started: quick start, the words used (with the glossary), the
colour key and privacy. Files and search: input formats, positions and names, search, exports and vendor files. How
scores are made: the rules from weights.yaml (the score, evidence weights, score bands, conditions, chromatin states
with their colours; anchors #term-<term>, #tiers, #state-<name>), reading a score, fine-mapping and the other settings.
Why these weights: scoring.py. Data and citing: the layers (what, source, version; rows, files and sha256 folded), the
samples, the Locus browser's tracks, the predicted allele effects, how to cite and the methods text for a paper. Run it
locally: the commands to score a confidential list on your own computer."""
from __future__ import annotations

import csv
import hashlib
import math
import re
from collections import Counter
from html import escape

from django.shortcuts import redirect, render
from django.urls import reverse
from django.utils.http import url_has_allowed_host_and_scheme
from django.utils.safestring import mark_safe

from snpscore import formats, package_version

from . import explore, figures, jobs, palette, search, serve

# AQUA-FAANG's ChromHMM states have no written definitions: the emission figure is the only one (docs/RESEARCH.md section 6),
# so the Methods table gives each state's label and model, and links the figure (one-line definitions: G to supply).
EMISSIONS = "https://salmobase.org/datafiles/datasets/Aqua-Faang/figures/chromHMM.png"
STATE_MODELS = {"Bivalent": "DevMap only", "Poised_enhancer_2": "BodyMap only", "Unknown_2": "gill only",  # separate models
                "Bivalent_or_mixed_active/polycomb": "ImmunoMap only", "Active_TSS_or_enhancer": "ImmunoMap tracks only",
                "Flanking_TSS_or_poised_enhancer": "ImmunoMap tracks only",
                "Weak_accessible_chromatin": "rainbow trout ImmunoMap only"}
TERM_TEXT = {  # weights.yaml evidence terms -> what fires them (see snpscore.scored)
    "active": "An active state (Active TSS or Active enhancer) in at least one of the conditions counted (all 27 by default).",
    "active_elsewhere": "An active state only in conditions left out of the count: it applies when the user chooses "
                        "conditions under the evidence weights (snpscore: --trait).",
    "weak": "A weak state in at least one condition counted, and no active state in any of them.",
    "coding": "A CDS change to the protein (missense, stop gained or lost, start lost) or of unknown effect.",
    "synonymous": "A synonymous CDS change (or stop retained): no amino-acid change (weight under review).",
    "splice": "In a splice region.",
    "utr": "In a 5' or 3' UTR.",
    "constrained": "Inside a GERP constrained element (65 fish) or a conserved non-coding element of pike; once if both.",
    "regbuild": "Inside an Ensembl regulatory feature with no AQUA-FAANG peak.",
    "molqtl": "A molQTL lead SNP: shown, not scored.",
    "motif": "Inside a robust ATAC peak, one allele matches a JASPAR 2024 vertebrate motif at p < 1e-5 and the other "
             "doesn't, at least 4 bits (16-fold) apart.",
    "pike": "The base aligns to northern pike in AQUA-FAANG's salmon-trout-pike alignment (gaps of up to 50 bp closed), "
            "where nothing is constrained: conservation counts its highest evidence, not a sum.",
    "summit": "Within 50 bp of an ATAC summit in the strongest quarter of its condition's peaks, inside a robust peak: "
              "shown, not counted until allelic imbalance tests it.",
    "chrombpnet": "Any of the 14 ChromBPNet models (six tissues, head kidney after three treatments, five embryo stages) "
                  "predicts that the alt allele changes ATAC-seq accessibility by at least 0.5 (|log2 fold change|, the "
                  "mean of the model's five fold models): counted once, however many models do. Precomputed for the "
                  "public SNPs inside the models' training peaks; other SNPs are not scored.",
}
GLOSSARY = [  # (anchor, term, definition)
    ("peak", "Robust ATAC peak", "An AQUA-FAANG open-chromatin peak reproduced across samples. States are only known inside these peaks."),
    ("blacklist", "Blacklisted", "A region where peaks can't be called: no peak there means 'can't tell', not 'inactive'."),
    ("lore", "LORe", "Region where the duplicated chromosomes still pair; genotyping probes may cross-hybridise."),
    ("strand_ambiguous", "A/T or C/G SNP", "Reads the same on both strands; needs care on arrays."),
    ("flank_variants", "Flank variants", "Other public variants within 35 bp: they can disturb a genotyping probe."),
    ("public_af", "MAF", "Minor allele frequency in 504 public fish, wild and farmed, pooled; your strain can differ."),
    ("molqtl", "molQTL lead SNP", "The SNP most associated with a gene's expression (eQTL) or a peak's accessibility (caQTL) "
     "in 12 AQUA-FAANG fish. Lead SNPs only, not fine-mapped; display only."),
    ("cm", "cM", "Position on the Brekke et al. 2023 linkage map (AquaGen), interpolated between markers."),
    ("known_locus", "Known locus", "A published SNP from the catalogue within {window:,} bp of yours."),
    ("ohnolog", "Ss4R duplicate", "The other copy of a gene from the salmonid genome duplication (Ss4R), from the "
     "AQUA-FAANG salmon-trout clades; also called its ohnolog."),
    ("coordinates", "Coordinates", "Ssal_v3.1, chromosomes 1–29. Layers use BED intervals; a SNP at 1-based pos is inside "
     "one when start < pos ≤ end."),
    ("effect", "Predicted allele effect", "What a ChromBPNet model, trained on one condition's ATAC-seq, predicts the alt "
     "allele does to accessibility around the SNP: a change in percent (log2 fold change), its rank among random public "
     "SNPs and a p-value. 14 models in Atlantic salmon; by the standard rules a change of at least 0.5 (log2) in any of "
     "them adds 1 to the score. A prediction, not a measurement."),
    ("sv", "Structural variant (SV)", "A deletion, duplication, inversion, insertion or any region, scored on the Structural "
     "variants tab by what it overlaps: per condition the strongest state of the peaks it overlaps, its most severe gene "
     "region, any GERP element or Ensembl feature; each kind counts once with the SNP weights, so an SV of one base scores "
     "as a SNP there. Coding consequences, motif changes and the assay check need a single base and are left out. "
     "Inversions count over their whole span (provisional)."),
    ("motif", "TF motif change", "One allele of a SNP in a robust ATAC peak matches a transcription factor motif "
     "(JASPAR 2024, p < 1e-5) and the other doesn't, at least 4 bits apart; motifs are predicted binding, not proof of it."),
    ("synthetic", "Synthetic", "Built from synthetic test data: not real results, never counted in scores."),
]
FORMATS = [  # (anchor, format, what is read, example built from the published vgll3 SNP)
    ("vcf", "VCF (.vcf, .vcf.gz)", "CHROM, POS, ID, REF and ALT only: genotype columns are never read or stored.",
     "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n25\t28996360\tvgll3_Met54Thr\tC\tT\t.\t.\t."),
    ("table", "SNP table (.tsv, .csv, .txt, optionally gzipped)", "A header naming the chromosome and position columns "
     "(header aliases below). Other columns are kept with the results as in_<name>.",
     "CHR,BP,SNP,A2,A1\n25,28996360,vgll3_Met54Thr,C,T"),
    ("plain", "Positions without a header (also the paste box)", "chrom pos, or chrom pos ref alt, separated by spaces, tabs or commas.",
     "25 28996360 C T\n25 28998410"),
    ("plink", "PLINK .bim and .map", ".bim: chromosome, id, cM, position, A1 (read as alt), A2 (read as ref). .map: the first four.",
     "25\tvgll3_Met54Thr\t0\t28996360\tT\tC"),
    ("illumina", "Illumina manifest (.csv)", "The [Assay] section: Chr and MapInfo, Name as id, the alleles from the SNP column.",
     "[Assay]\nName,Chr,MapInfo,SNP\nvgll3_Met54Thr,25,28996360,[C/T]"),
    ("axiom", "Axiom annotation (.csv)", "'#%' header lines, then Probe Set ID, Chromosome, Physical Position and Allele A/B.",
     '#%chip_type=example\n"Probe Set ID","Chromosome","Physical Position","Allele A","Allele B"\n"vgll3_Met54Thr","25","28996360","C","T"'),
    ("rsid", "rs IDs only (.txt, .tsv)", "One rs ID per line, optionally under an id header (or a table whose id column holds rs IDs "
     "and that has no chromosome and position columns). Each is placed at its Ssal_v3.1 position from EVA release 9 (the "
     "results' position_source column says rsid). rs IDs that are not in the release's table, or sit on several Ssal_v3.1 "
     "positions, are rejected as unknown_rsid and listed in the upload QC.", "id\nrs863754587\nrs863785818"),
    ("sv", "Structural variants (the Structural variants tab)", "Deletions, duplications, inversions, insertions or any regions, "
     "each scored by the functional evidence it overlaps, with the same weights as a SNP (each kind counted once; an SV of one "
     "base scores as a SNP there). A VCF of SVs (END, SVLEN and SVTYPE in INFO, symbolic alleles such as <DEL>, or sequence "
     "alleles; the padding base before an event is left out, an insertion or breakend is the two bases of its junction); a BED "
     "file (0-based start); a table whose header names chrom, start and end (or svlen), optionally id and svtype; or lines of "
     "'chrom:start-end [type] [id]' or 'chrom start end [type] [id]', 1-based and inclusive (also the paste box: commas and "
     "kb/Mb allowed). Coding consequences, TF motif changes, the assay check and allele frequencies need a single base and "
     "are left out.",
     "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n25\t28996000\tdel1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=28997000\n"
     "\nor\n25:28,996,001-28,997,000 DEL del1"),
    ("gwas", "GWAS summary statistics", "GCTA-fastGWA, PLINK2 .glm, regenie, BOLT-LMM or GEMMA output, or a table with chrom, "
     "pos and p (optionally alleles, beta, se, af and n). Alleles are turned to the Ssal_v3.1 reference (alt = effect allele) "
     "using the genome, else the 504-fish panel sites; p values are read as text, so p = 1e-400 stays 400 on the -log10 scale.",
     "CHR\tPOS\tA1\tA2\tBETA\tSE\tP\n25\t28996360\tT\tC\t0.44\t0.039\t2.6e-30"),
]
STANDARD = ("provisional", "active_states", "weak_states", "weights", "tiers", "presets")  # weights.yaml blocks shown as tables
LAYERS = {  # layer -> (what it is, source) for the Data page; other layers fall back to their manifest description
    "chromatin": ("Chromatin state in 27 tissues and stages, inside robust ATAC peaks", "AQUA-FAANG"),
    "region": ("Genic region: CDS, splice region, UTR, exon or intron", "Ensembl"),
    "regbuild": ("Regulatory build: promoters, enhancers, open chromatin", "Ensembl"),
    "gerp": ("Constrained elements in a 65-fish alignment (GERP)", "Ensembl Compara"),
    "pike": ("Sequence that aligns to northern pike (salmon-trout-pike alignment)", "AQUA-FAANG"),
    "cne": ("Conserved non-coding elements of northern pike, projected through the salmon-trout-pike alignment",
            "Baudement et al. 2026 (AQUA-FAANG)"),
    "summit": ("ATAC-seq summits inside robust peaks: distance and signal strength", "AQUA-FAANG"),
    "blacklist": ("Regions where ATAC peaks can't be called", "AQUA-FAANG"),
    "lore": ("Late-rediploidized (LORe) regions", "AQUA-FAANG"),
    "gene": ("Nearest gene", "Ensembl"),
    "transcripts": ("Transcript models, for drawing genes", "Ensembl"),
    "gene_ortholog": ("Human and zebrafish orthologs", "Ensembl Compara"),
    "ss4r": ("Ss4R duplicate of the nearest gene (salmonid genome duplication)", "AQUA-FAANG"),
    "flank_variants": ("Public variants within 35 bp (probe flanks)", "504-fish panel"),
    "public_af": ("Allele frequencies in 504 public fish, pooled", "504-fish panel"),
    "synchrosmolt_af": ("Allele frequencies in the Synchrosmolt parents, whole-genome sequenced", "Synchrosmolt (NMBU)"),
    "motif": ("TF motif changes at SNPs in robust ATAC peaks (879 vertebrate motifs)", "JASPAR 2024"),
    "chrombpnet_gill": ("Predicted effect of the alt allele on gill ATAC-seq accessibility (a ChromBPNet model's "
                        "prediction; shown, not counted in scores)", "salmo-chrombpnet (NMBU)"),
    "chrombpnet": ("Predicted effect of the alt allele on ATAC-seq accessibility by 14 ChromBPNet models, with p-values "
                   "(counted from a change of 0.5, log2, in any model)", "salmo-chrombpnet (NMBU)"),
    "axiom": ("SNPs on the Axiom array of the Complex Gill Disease study, with frequencies in 1,710 fish", "ENA PRJEB107807"),
    "molqtl": ("molQTL lead SNPs in 12 fish (display only)", "nf-RASQUAL"),
    "cm": ("Genetic map position (cM)", "Brekke et al."),
    "expression": ("Expression of the nearest gene per tissue", "nf-RASQUAL RNA-seq"),
}
# Methods benchmark figure: (set in the release's benchmark TSVs, label, colour, marker) and (feature, label) rows
BENCH_SETS = [("known_loci", "Known loci", palette.GREY[900], "diamond"), ("molqtl:ca", "caQTL leads", palette.GREY[500], "square"),
              ("molqtl:e", "eQTL leads", palette.ACCENT, "circle")]
BENCH_FEATURES = [("chromatin", "ATAC peak"), ("evidence = active", "Active state"), ("region_class = CDS", "CDS"),
                  ("evidence = utr", "UTR"), ("gerp", "GERP constrained"), ("tier <= 2", f"Score {figures.cuts()[1]}+")]
BENCH_AXIS = (1 / 8, 64)  # enrichment axis (log2); intervals beyond it end in an arrow
ENA = "https://www.ebi.ac.uk/ena/browser/view/{}"
AQUAFAANG_PROJECTS = [  # (atlas, assay, ENA project); docs/RESEARCH.md section 6
    ("BodyMap", "RNA-seq", "PRJEB47409"), ("BodyMap", "ATAC-seq", "PRJEB47408"), ("BodyMap", "ChIP-seq", "PRJEB55063"),
    ("DevMap", "RNA-seq", "PRJEB51855"), ("DevMap", "ATAC-seq", "PRJEB51854"), ("DevMap", "ChIP-seq", "PRJEB53399"),
    ("ImmunoMap", "RNA-seq", "PRJEB50076"), ("ImmunoMap", "ATAC-seq", "PRJEB50077"), ("ImmunoMap", "ChIP-seq", "PRJEB56698")]
# The 2026 gill ATAC-seq is not in ENA yet (AQUA-FAANG README on salmobase, 2026-11-20)
BODYMAP_FISH = [("Immature female", "J8, J9, J10"), ("Immature male", "J15, J16, J18"), ("Mature female", "A14, A15, A24"),
                ("Mature male", "A19, A20, A22")]
CITATIONS = [  # (what, reference, DOI or URL): wording provisional (author lists to confirm)
    ("AQUA-FAANG chromatin states, ATAC peaks and signal", "Baudement M-O, Perojil Morata D, Gillard GB, ..., Kent MP, Lien S, "
     "Macqueen DJ. Developmental contexts of gene-regulatory evolution following whole genome duplication in salmonids. "
     "Nat Ecol Evol 2026;10:1959-1981.", "https://doi.org/10.1038/s41559-026-03171-6"),
    ("504-fish panel allele frequencies, molQTL and expression", "Nguyen DT, Sandve SR, Lien S, Grønvold L. BMC Genomics "
     "2025;26:1070.", "https://doi.org/10.1186/s12864-025-12302-5"),
    ("Samples of most of the 504-fish panel", "Bertolotti et al. 2020 (ENA PRJEB38061).", ENA.format("PRJEB38061")),
    ("Genetic map (cM)", "Brekke et al. 2023, Scientific Reports (map file: bioRxiv 2023.06.07.543993 v2).",
     "https://doi.org/10.1038/s41598-023-47208-3"),
    ("rs IDs and ICSASG_v2 positions", "European Variation Archive, release 9 (Salmo salar).", "https://www.ebi.ac.uk/eva/"),
    ("FAANG data portal", "Harrison PW et al. 2021, Frontiers in Genetics 12:639238.", "https://doi.org/10.3389/fgene.2021.639238"),
    ("SalmoBase", "Samy et al. 2017, BMC Genomics 18.", "https://salmobase.org/"),
    ("Genes, regulatory build, GERP", "Ensembl release 116 (Salmo salar, Ssal_v3.1).", "https://www.ensembl.org/Salmo_salar/"),
]


HELP_PAGES = [  # (url name, title): the Help pages, in the contents box's order (G, 2026-11-28)
    ("help", "Getting started"), ("help_files", "Files and search"), ("methods", "How scores are made"),
    ("scoring", "Why these weights"), ("about_data", "Data and citing"), ("run_locally", "Run it locally")]


def contents(current, sections):
    """The Help contents box: [{title, url, current, sections}] of every Help page, the open one (url name `current`)
    with its sections [(anchor, title)]."""
    return [{"title": title, "url": reverse(f"snpportal:{name}"), "current": name == current,
             "sections": sections if name == current else []} for name, title in HELP_PAGES]


def help_title(name):
    return dict(HELP_PAGES)[name]


def _version(layer):
    """'Ensembl 116' for Ensembl layers, else the year of its citation, else ''."""
    text = f"{layer.get('citation', '')} {layer.get('url', '')}"
    release = re.search(r"release[- ](\d+)", text)
    if release and "nsembl" in text:
        return f"Ensembl {release.group(1)}"
    year = re.search(r"\b(?:19|20)\d\d\b", layer.get("citation", ""))
    return year.group(0) if year else ""


def release_facts(m):
    """One line of release statistics from the manifest."""
    layers = {x["name"]: x for x in m.get("layers", [])}
    conditions = [c for c in layers.get("chromatin", {}).get("columns", []) if c != "summary"]
    facts = [f"{len(layers)} layers"] + ([f"{len(conditions)} chromatin conditions"] if conditions else [])
    for name, label in [("chromatin", "ATAC peaks"), ("gene", "genes"), ("public_af", "public variants")]:
        if layers.get(name, {}).get("rows"):
            facts.append(f"{layers[name]['rows']:,} {label}")
    if (m.get("catalog") or {}).get("rows"):
        facts.append(f"{m['catalog']['rows']} known loci")
    return ", ".join(facts)


def data(request):
    """/snp/help/data/, Data and citing: what each layer is, its source and version (rows, files, checksums and
    signal tracks under a closed fold), the samples, the Locus browser's tracks, the predicted allele effects, how to
    cite and the methods text for a paper."""
    info, m = jobs.release_info(), jobs.manifest()
    layers = []
    for x in m.get("layers", []):
        what, source = LAYERS.get(x["name"], (x.get("description", "").split(";")[0].split(" (")[0], (x.get("citation") or "").split(",")[0]))
        layers.append(dict(x, what=what, source=source, version=_version(x), link=x.get("url") or (x.get("urls") or [None])[0]))
    files = []
    if m.get("alias"):
        a = m["alias"]
        files.append(("alias.parquet", "Chromosome names accepted in uploads and search (25, chr25, ssa25, NC_059466.1, ...)",
                      a.get("rows"), a.get("sha256"), a.get("url"), a.get("source_file")))
    if m.get("rsid"):
        r = m["rsid"]
        files.append((r.get("file", "rsid.parquet"), f"rs IDs of EVA release 9 on Ssal_v3.1 and ICSASG_v2, for search and rs-ID uploads "
                      f"({r.get('left_out', 0):,} rs IDs on several Ssal_v3.1 positions left out)", r.get("rows"), r.get("sha256"),
                      (r.get("urls") or [None])[0], r.get("source_file")))
    if m.get("catalog"):
        c = m["catalog"]
        files.append((c.get("file", "catalog/known_loci.tsv"), f"Known-loci catalogue; uploads within {c.get('window', 0):,} bp get a badge",
                      c.get("rows"), c.get("sha256"), None, None))
    for name, sha in (m.get("files") or {}).items():
        files.append((name, {"weights.yaml": "Scoring rules", "tracks.yaml": "Signal track registry"}.get(name, ""),
                      None, sha, None, None))
    if (jobs.release() / "pool" / "pool.parquet").exists():
        files.append(("pool/pool.parquet", "Public variants annotated with this release (gene pages, candidate lists)", None, None, None, None))
    from . import results
    salmon = jobs.species()["key"] == jobs.SALMON["key"]
    sections = [("layers", "Annotation layers"), ("samples", "Samples"), ("aquafaang-tracks", "Locus browser tracks"),
                ("predicted-effects", "Predicted allele effects"), ("cite", "How to cite"), ("methods-text", "Methods text for a paper")]
    return render(request, "snpportal/about_data.html", {
        "nav": "help", "title": help_title("about_data"), "contents": contents("about_data", sections),
        "text": methods_text(m, jobs.weights() or {}), "layer_citations": citations(m), "release": info, "layers": layers, "files": files, "facts": release_facts(m),
        "built": f"Release {info['version']} ({info['assembly']})" + (f", built {info['created']}" if info.get("created") else ""),
        "genome": m.get("genome", {}).get("url"), "chromosomes": len(m.get("chrom_sizes") or {}),
        "tracks": track_summary(), "citations": CITATIONS if salmon else release_citations(m),
        "samples": None if salmon else jobs.species().get("samples") or [], "salmon": salmon, "known_loci": jobs.release_info()["known_loci"],
        "projects": [(atlas, assay, acc, ENA.format(acc)) for atlas, assay, acc in AQUAFAANG_PROJECTS], "fish": BODYMAP_FISH,
        "population": next((x.get("population") for x in m.get("layers", []) if x["name"] == "public_af"), None),
        "effects": [(label, k, results.score_rule(jobs.weights() or {}, name)) for name, label, k in jobs.score_sets()]})


def release_citations(m):
    """[(what, reference, URL or '')] from the release's own layers, each citation once: for a release whose sources
    are not CITATIONS' (another species than Atlantic salmon)."""
    out = {}
    for layer in list(m.get("layers", [])) + [dict(m.get("rsid") or {}, name="rsid"), dict(m.get("synteny") or {}, name="synteny")]:
        ref = layer.get("citation")
        if ref:
            what = LAYERS[layer["name"]][0] if layer["name"] in LAYERS else {
                "rsid": "rs IDs", "synteny": "Ss4R blocks"}.get(layer["name"], layer["name"].replace("_", " "))
            doi = re.search(r"doi:(\S+)", ref)
            out.setdefault(ref, [[], ref, f"https://doi.org/{doi.group(1).rstrip('.,;)')}" if doi else ""])[0].append(what)
    return [("; ".join(dict.fromkeys(whats)), ref, url) for whats, ref, url in out.values()]


def track_summary():
    """Track registry counts {tissues, rows: [(assay, [n per tissue], total)], n, assays, chromhmm, replicates, defaults},
    or None."""
    try:
        from .lib import tracks
        cfg = tracks.load_tracks(jobs.release())
    except (ImportError, OSError, ValueError):
        return None
    rows = cfg.get("tracks", [])
    counts = Counter((t["assay"], t["tissue"]) for t in rows)
    order = list(palette.TISSUES) + ["Sperm", "HeadKidney", "DistalIntestine"]
    tissues = sorted({t["tissue"] for t in rows}, key=lambda t: (order.index(t) if t in order else len(order), t))
    assays = sorted({t["assay"] for t in rows}, key=lambda a: (a not in ("ATAC", "RNA"), a == "Input", a))
    return {"tissues": tissues, "rows": [(a, [counts.get((a, t), 0) for t in tissues], sum(counts[(a, t)] for t in tissues)) for a in assays],
            "n": len(rows), "kinds": sorted({"ChIP" if a not in ("ATAC", "RNA") else a for a in assays}, key=("ATAC", "RNA", "ChIP").index),
            "chromhmm": len(cfg.get("chromhmm", [])), "replicates": sorted(Counter(t.get("replicate") for t in rows if t.get("replicate")).items()),
            "defaults": cfg.get("defaults") or {}, "generated": cfg.get("generated"), "hosts": cfg.get("hosts") or []}


def benchmark_rows(name="benchmark.tsv"):
    """Rows of a release benchmark TSV ('#' lines skipped); a row without a set column is from the known loci."""
    path = jobs.release() / name
    if not path.exists():
        return []
    with open(path, newline="") as f:
        rows = list(csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t"))
    return [dict(r, set=r.get("set") or "known_loci") for r in rows if r.get("share_pos") not in (None, "") and r.get("positives")]


def benchmark_notes():
    """The '#' lines of the release's benchmark TSVs (matching rule, intervals, molQTL caveats), each once."""
    out = []
    for name in ("benchmark.tsv", "benchmark_molqtl.tsv"):
        path = jobs.release() / name
        if path.exists():
            with open(path) as f:
                out += [line.rstrip("\n") for line in f if line.startswith("#") and line.rstrip("\n") not in out]
    return out


def benchmark_sets():
    """({set: {feature: row}} for the BENCH_SETS in benchmark.tsv and benchmark_molqtl.tsv, synthetic: a file says
    SYNTHETIC in its '#' lines)."""
    out, synthetic = {}, False
    for name in ("benchmark.tsv", "benchmark_molqtl.tsv"):
        for r in benchmark_rows(name):
            out.setdefault(r["set"], {})[r["feature"]] = r
        path = jobs.release() / name
        if path.exists():
            with open(path) as f:
                synthetic = synthetic or any(line.startswith("#") and "SYNTHETIC" in line for line in f)
    return {s: out[s] for s, *_ in BENCH_SETS if s in out}, synthetic


def _float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def benchmark_svg(sets, desc="", synthetic=False):
    """Enrichment over matched controls on a log scale with 95% intervals: a row per BENCH_FEATURES item, a mark per
    set (shape and colour from BENCH_SETS); intervals beyond the axis end in an arrow; a set with no hit gets '0 of n'."""
    left, plot, row, top = 128, 360, 34, 4
    lo, hi = (math.log2(v) for v in BENCH_AXIS)
    shown = [b for b in BENCH_SETS if b[0] in sets]

    def x(v):
        return left + plot * (min(max(math.log2(v), lo), hi) - lo) / (hi - lo)

    def mark(shape, cx, cy, fill, tip):
        tip = f"<title>{escape(tip)}</title>"
        if shape == "circle":
            return f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.5" fill="{fill}">{tip}</circle>'
        if shape == "square":
            return f'<rect x="{cx - 4:.1f}" y="{cy - 4:.1f}" width="8" height="8" fill="{fill}">{tip}</rect>'
        return f'<path d="M{cx:.1f} {cy - 5.5:.1f}L{cx + 5.5:.1f} {cy:.1f}L{cx:.1f} {cy + 5.5:.1f}L{cx - 5.5:.1f} {cy:.1f}Z" fill="{fill}">{tip}</path>'

    bottom = top + row * len(BENCH_FEATURES)
    parts = []
    for v in (1 / 8, 1 / 4, 1 / 2, 1, 2, 4, 8, 16, 32, 64):
        parts.append(f'<line x1="{x(v):.1f}" x2="{x(v):.1f}" y1="{top}" y2="{bottom}" '
                     f'stroke="{palette.GREY[700] if v == 1 else palette.GREY[200]}"/>'
                     + figures._text(x(v), bottom + 13, f"1/{round(1 / v)}" if v < 1 else f"{v:g}", "middle", font_size=10, fill=palette.GREY[700]))
    for i, (feature, label) in enumerate(BENCH_FEATURES):
        y0 = top + i * row
        parts.append(figures._text(left - 8, y0 + row / 2 + 4, label, "end"))
        for j, (s, name, fill, shape) in enumerate(shown):
            r = sets[s].get(feature)
            if not r:
                continue
            y = y0 + row / 2 + (j - (len(shown) - 1) / 2) * 8
            e, low, high = (_float(r.get(k)) for k in ("enrichment", "enrichment_low", "enrichment_high"))
            sp, sc = _float(r.get("share_pos")) or 0, _float(r.get("share_ctrl")) or 0
            tip = (f"{name}, {label}: {100 * sp:.1f}% vs {100 * sc:.1f}% of matched controls"
                   + (f", {e:.2f}x" if e else "") + (f" (95% interval {low:.2f}-{high:.2f})" if low and high else ""))
            if not e and not sp:  # no hit: the interval spans the whole axis and says nothing
                parts.append(figures._text(left + 4, y + 3.5, f"0 of {r.get('positives')}", font_size=9, fill=fill))
                continue
            if low and high:
                parts.append(f'<line x1="{x(low):.1f}" x2="{x(high):.1f}" y1="{y:.1f}" y2="{y:.1f}" stroke="{fill}" stroke-width="1.5"/>')
                for end, out, sign in ((low, low < BENCH_AXIS[0], -1), (high, high > BENCH_AXIS[1], 1)):
                    if out:
                        tip_x = x(end) + 3 * sign
                        parts.append(f'<path d="M{tip_x:.1f} {y:.1f}L{tip_x - 5 * sign:.1f} {y - 3:.1f}L{tip_x - 5 * sign:.1f} {y + 3:.1f}Z" fill="{fill}"/>')
            if e:
                parts.append(mark(shape, x(e), y, fill, tip))
    parts.append(figures._text(left, bottom + 28, "Enrichment over matched controls (log scale; bars: 95% intervals)",
                               font_size=10, fill=palette.GREY[700]))
    lx, ly = 6, bottom + 46
    for s, name, fill, shape in shown:
        n = next(iter(sets[s].values())).get("positives", "")
        text = f"{name} (n = {int(n):,})" if str(n).isdigit() else name
        parts.append(mark(shape, lx + 5, ly - 4, fill, text) + figures._text(lx + 14, ly, text, font_size=11))
        lx += 34 + 6.2 * len(text)
    return figures.svg(left + plot + 24, ly + 6, "Benchmark against matched controls", desc, "".join(parts), synthetic)


def benchmark_tsv(sets):
    """The shown sets' rows (every feature) as TSV."""
    cols = ["set", "trait", "feature", "positives", "controls", "share_pos", "share_ctrl", "enrichment", "enrichment_low",
            "enrichment_high"]
    return "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c) or "") for c in cols) + "\n"
                                             for rows in sets.values() for r in rows.values())


def methods(request):
    """/snp/help/scores/, How scores are made: the rules from weights.yaml (the score, evidence weights, score bands
    with the benchmark, conditions, chromatin states with their colours), reading a score, fine-mapping and the other
    settings (each closed). The benchmark is a figure when the release has benchmark_molqtl.tsv
    (?download=benchmark.svg, benchmark_figure.tsv), else one line on the known loci (?download=benchmark.tsv)."""
    w = jobs.weights() or {}
    rows, what = benchmark_rows(), request.GET.get("download")
    if what == "benchmark.tsv" and rows:
        header = explore.provenance("benchmark of the known loci (n = %s, smoke test only)" % rows[0]["positives"], trait="all")
        return explore.download((jobs.release() / "benchmark.tsv").read_text(), "benchmark.tsv", request, header)
    sets, synthetic = benchmark_sets()
    fig = None
    if "molqtl:ca" in sets or "molqtl:e" in sets:  # with the molQTL sets the benchmark is a figure, else one line
        what_is = "benchmark of the known loci and nf-RASQUAL lead SNPs against matched controls"
        header = explore.provenance(what_is, trait="all") + benchmark_notes()  # the full caveat travels with the files
        if what == "benchmark.svg":
            note = " ".join(line[2:] for line in header)
            return explore.download(benchmark_svg(sets, note, synthetic), "benchmark.svg", request, [])
        if what == "benchmark_figure.tsv":
            return explore.download(benchmark_tsv(sets), "benchmark_figure.tsv", request, header)
        base = reverse("snpportal:methods")
        fig = {"name": "benchmark", "title": "Benchmark against matched controls", "svg": mark_safe(benchmark_svg(sets, "", synthetic)),
               "info": "How much more often positives have each kind of evidence than controls: 10 public SNPs per positive "
                       "in the same distance-to-gene bin and, where the positive has one, the same public MAF bin; tiers "
                       "for all conditions, with the provisional weights. caQTLs share the ATAC data, so eQTLs are the "
                       "fairer test; leads from 12 fish carry winner's curse. Intervals assume simple random sampling.",
               "svg_url": f"{base}?download=benchmark.svg", "tsv_url": f"{base}?download=benchmark_figure.tsv"}
    cuts = list(w.get("tiers") or [])
    tiers = [(i + 1, f"score {c} or more" if i == 0 else f"score {c} to {cuts[i - 1] - 1}") for i, c in enumerate(cuts)]
    if cuts:
        tiers.append((len(cuts) + 1, f"score below {cuts[-1]}: no evidence found (not evidence of no effect)"))
    active, weak = w.get("active_states") or [], w.get("weak_states") or []
    states = [(name, name.replace("_", " "), _swatch(f"st-{name}", palette.state(name)[0]), palette.state(name)[2],
               STATE_MODELS.get(name, "BodyMap and DevMap"), "active" if name in active else "weak" if name in weak else "")
              for name in palette.STATES]
    blocks = [(name, name.replace("_", " "), [(k, _flat(v)) for k, v in (value.items() if isinstance(value, dict) else [("value", value)])])
              for name, value in w.items() if name not in STANDARD]
    from . import results
    from .rules import LABELS as labels  # the mixer's names for the terms
    finemap = w.get("finemap") or {}
    sections = [("score", "The score"), ("weights", "Evidence weights"), ("tiers", "Score bands"), ("presets", "Conditions"),
                ("states", "Chromatin states"), ("reading", "Reading a score")] + ([("finemap", "GWAS fine-mapping")] if finemap else []) \
        + ([("settings", "All settings")] if blocks else [])
    return render(request, "snpportal/methods.html", {
        "nav": "help", "title": help_title("methods"), "contents": contents("methods", sections),
        "states": states, "emissions": EMISSIONS, "tiers": tiers, "blocks": blocks, "shares": shares_text(),
        "weights": [(name, labels.get(name, name), value, TERM_TEXT.get(name, ""))
                    for name, value in sorted((w.get("weights") or {}).items(), key=lambda kv: -kv[1])],
        "finemap": finemap, "benchmark": rows[0]["positives"] if rows else None, "benchmark_fig": fig,
        "effects": [(label, k, results.score_rule(w, name)) for name, label, k in jobs.score_sets()]})


def _swatch(cls, fill):
    """A colour key swatch's classes: white fills get an outline (palette.edge)."""
    return f"{cls} sp-edge" if palette.edge(fill) else cls


def shares_text():
    """'0.38%, 6.5% and 15%': the shares of the public SNPs the default score bands hold from the top (scoring 5+, 3+
    and 1+), or '' without a public pool."""
    shares = jobs.reference_shares()
    return f"{', '.join(jobs.share_text(x) for x in shares[:-1])} and {jobs.share_text(shares[-1])}" if shares else ""


def tier_rules(w):
    """[(tier, its scores in words, a note)] from weights.yaml's cut-offs, e.g. (1, '5 or more', 'the strongest evidence'),
    (2, '3 to 4', ''), ..., (4, 'below 1', 'no evidence found (not evidence of no effect)')."""
    cuts = list((w or {}).get("tiers") or [])
    out = [(i + 1, f"{c} or more" if i == 0 else f"{c} to {cuts[i - 1] - 1}" if c < cuts[i - 1] - 1 else f"{c}",
            "the strongest evidence" if i == 0 else "") for i, c in enumerate(cuts)]
    return out + [(len(cuts) + 1, f"below {cuts[-1]}", "no evidence found (not evidence of no effect)")] if cuts else []


def colour_key(w):
    """Help's colour key (G, 2026-11-27): [(heading, [(swatch classes, text on the swatch, meaning)], (url, text) or
    None)], in palette.py's colours through the classes that colour the Table and the cards (chromatin states in the
    viewer's palette)."""
    from . import browser, results
    edge = _swatch
    states = {}
    for name in palette.ABBR:  # one swatch per colour and short name: Flanking up- and downstream share theirs
        states.setdefault(palette.STATES[name], []).append(name)
    return [
        ("Score bands", [(edge(f"sp-tier-{t}", palette.TIERS[t][0]), figures.bands()[t], f"score {scores}" + (f": {note}" if note else ""))
                   for t, scores, note in tier_rules(w)], None),
        ("Chromatin states", [(edge(f"st-{names[0]}", fill), abbr, " / ".join(n.replace("_", " ") for n in names))
                              for (fill, abbr), names in states.items()] + [("sp-edge", "", "no peak")],
         (reverse("snpportal:methods") + "#states", "What each counts as")),
        ("Gene region", [(edge(f"sp-region-{k}", fill), "", results.REGION_LABELS[k]) for k, fill in palette.REGIONS.items()], None),
        ("Tissues", [(cls, "", label) for cls, label in browser.tissue_legend()], None),
        ("Predicted allele effects", [("sp-effect-up", "", "up: the alt allele predicted more accessible"),
                                      ("sp-effect-down", "", "down: less accessible")], None),
        ("Assay check", [(edge(f"sp-assay-{k}", fill), "", k.replace("_", " ")) for k, fill in palette.ASSAY.items()], None)]


def tier_of(score, w):
    """The tier of a score under weights.yaml's cut-offs."""
    cuts = list((w or {}).get("tiers") or [])
    return next((i + 1 for i, c in enumerate(cuts) if score >= c), len(cuts) + 1)


def tier_example(w):
    """One worked example from the current weights: 'an active chromatin state alone scores 3 (tier 2); with a conserved
    element as well, 3 + 2 = 5 (tier 1)', or '' when either weight is 0."""
    weights = (w or {}).get("weights") or {}
    a, c = weights.get("active") or 0, weights.get("constrained") or 0
    if not (a and c and (w or {}).get("tiers")):
        return ""
    return (f"an active chromatin state alone scores {a} (band {figures.bands()[tier_of(a, w)]}); with a conserved element as well, "
            f"{a} + {c} = {a + c} (band {figures.bands()[tier_of(a + c, w)]})")


def _flat(value):
    """A weights.yaml value as text: lists joined with commas, mappings as 'key = value; ...'."""
    if isinstance(value, dict):
        return "; ".join(f"{k} = {_flat(v)}" for k, v in value.items())
    if isinstance(value, (list, tuple)):
        return ", ".join(_flat(v) for v in value)
    return str(value)


def methods_text(m, w):
    """(paragraphs, references) for a paper's methods: lib.export.methods_text when this snpscore has it, else a
    short paragraph from the manifest."""
    try:
        from .lib import export
        body, _, tail = export.methods_text(m, w, release_dir=jobs.release()).partition("\n\nReferences\n")
        cited = [x["citation"] for x in m.get("layers", []) if x.get("citation")]  # listed with their layers below
        refs = [r[2:] for r in tail.splitlines() if r.startswith("- ") and not any(r[2:].startswith(c) for c in cited)]
        return [p.strip() for p in body.split("\n\n") if p.strip()], refs
    except (ImportError, AttributeError, TypeError, KeyError, ValueError):
        pass
    layers = {x["name"] for x in m.get("layers", [])}
    scores = [(x.get("label") or x["name"]) + (f" ({len(x['models'])} models)" if x.get("models") else "")
              for x in m.get("layers", []) if x.get("format") in ("variant_scores", "variant_score_set")]
    counted = bool((w or {}).get("variant_scores"))  # G has set a percentile for a score layer
    n = len([c for c in explore.layer("chromatin").get("columns", []) if c != "summary"])
    text = (f"SNPs were annotated with snpscore {m.get('snpscore_version') or ''} against release {m.get('version')} on "
            f"{m.get('assembly', 'Ssal_v3.1')}: AQUA-FAANG robust ATAC peaks with their ChromHMM state in {n} conditions"
            + (", Ensembl 116 genic region classes and the nearest gene" if "region" in layers else "")
            + (", the Ensembl regulatory build" if "regbuild" in layers else "")
            + (", GERP constrained elements from the Ensembl Compara 65-fish alignment" if "gerp" in layers else "")
            + (", sequence aligned to northern pike in the AQUA-FAANG salmon-trout-pike alignment" if "pike" in layers else "")
            + (", the conserved non-coding elements of pike (Baudement et al. 2026) projected through that alignment"
               if "cne" in layers else "")
            + (", the nearest ATAC-seq summit and its signal" if "summit" in layers else "")
            + (" and allele frequencies of the 504-fish reference panel" if "public_af" in layers else "")
            + ". Each SNP's tier_score is the sum of the weights of its evidence over all conditions, and tiers "
              "are cut-offs on that score (rules in weights.yaml, sha256 given in each download; PROVISIONAL)."
            + (f" Model predictions of each alt allele's effect ({', '.join(scores)}) are reported beside the scores"
               + ("." if counted else " and are not part of the score.") if scores else ""))
    return [text], []


def citations(m):
    """Distinct layer citations, in manifest order, with the layers that use each."""
    seen = {}
    for layer in m.get("layers", []):
        if layer.get("citation"):
            seen.setdefault(layer["citation"], []).append(layer["name"])
    return list(seen.items())


def help_page(request):
    """/snp/help/, Getting started: the quick start, the words used (the glossary folded under them), the colour key and
    privacy."""
    w, window = jobs.weights() or {}, (jobs.manifest().get("catalog") or {}).get("window") or 50_000
    sections = [("quick-start", "Quick start"), ("words", "Words used"), ("colours", "Colour key"), ("privacy", "Privacy")]
    return render(request, "snpportal/help.html", {
        "nav": "help", "title": help_title("help"), "contents": contents("help", sections),
        "tiers": tier_rules(w), "example": tier_example(w), "key": colour_key(w), "window": window,
        "glossary": [(a, t, text.format(window=window)) for a, t, text in GLOSSARY if a != "known_locus"],  # under Words used
        "keep_hours": jobs.keep_text(), "local": jobs.local()})


def help_files(request):
    """/snp/help/files/, Files and search: input formats with examples, positions and names (other assemblies,
    chromosome names, rs IDs, chip manifests), search syntax, exports and vendor files; the details are closed items
    that a link to their #id opens."""
    from snpscore.annotate import conversions
    from .lib import export, panel
    try:
        from snpscore.annotate import ASSEMBLY_WARNING
    except ImportError:
        ASSEMBLY_WARNING = 0.10
    sections = [("formats", "Input formats"), ("positions", "Positions and names"), ("search", "Search"),
                ("exports", "Exports and vendor files")]
    choices = dict(jobs.position_choices())
    return render(request, "snpportal/help_files.html", {
        "nav": "help", "title": help_title("help_files"), "contents": contents("help_files", sections), "formats": FORMATS,
        "aliases": [(name, ", ".join(names)) for name, names in formats.ALIASES.items()],
        "chrom_aliases": chrom_aliases("25"), "assembly_share": f"{ASSEMBLY_WARNING:.0%}",
        "conversions": [v["label"] for k, v in conversions(jobs.manifest()).items() if k in choices], "flank": "flank" in choices,
        "searches": jobs.species().get("searches") or search.EXAMPLES,
        "max_mb": f"{float(jobs.setting('SNPPORTAL_MAX_UPLOAD_MB', 300)):g}", "max_snps": int(jobs.setting("SNPPORTAL_MAX_SNPS", jobs.MAX_SNPS)),
        "vendor_cap": int(jobs.setting("SNPPORTAL_MAX_VENDOR_SNPS", 50_000)), "locus_name": export.locus_name("25", 28996360, {"25"}),
        "bins": (panel.INFINIUM_I_MIN, panel.INFINIUM_I_POLYPLOID, panel.INFINIUM_II_MIN), "close_bp": panel.CLOSE_BP})


def chrom_aliases(chrom):
    """The names alias.parquet accepts for one chromosome (lower case, as stored), e.g. chr25, ssa25, nc_059466.1."""
    path = jobs.release() / "alias.parquet"
    if not path.exists():
        return []
    return [a for a, in jobs.connect([jobs.release()]).execute(
        f"SELECT alias FROM read_parquet({formats.lit(path)}) WHERE chrom = ? AND alias <> chrom ORDER BY alias", [chrom]).fetchall()]


def run_locally(request):
    """/snp/help/run-locally/: how to score a confidential list on your own computer with the same release and settings:
    the portal with Python (conda, or a venv, with Python 3.12 by name: G, 2026-12-12, after a venv took macOS's 3.9)
    or with Docker (G, 2026-12-11: either, for 0.2.0; the commands name this version), snpscore on the command line
    (tiers for all conditions, as the portal; its single-tissue presets named as an aside), and on a local install,
    its data releases."""
    info, presets = jobs.release_info(), jobs.presets()
    folder = f"release/{info['version']}"
    # A release built locally has its own manifest.json (build date, local genome path), so it is checked by its layers:
    # one sha256 over the sorted 'name sha256' lines of the manifest's layers (each a parquet that builds byte-identically)
    lines = sorted(f"{x['name']} {x.get('sha256')}\n" for x in info["layers"])
    local = jobs.local()
    sections = [("install", "With Python"), ("docker", "With Docker"), ("command-line", "From the command line")] + (
        [("releases", "Data releases")] if local else [])
    version = package_version()  # the install commands name this version's tag and image (none in a source tree)
    return render(request, "snpportal/run_locally.html", {
        "nav": "help", "title": help_title("run_locally"), "contents": contents("run_locally", sections), "release": info, "folder": folder,
        "cli": [(jobs.stored_preset(v, jobs.weights()["presets"]), label) for v, label in presets
                if v != "all" and jobs.stored_preset(v, jobs.weights()["presets"])],
        "layers_sha256": hashlib.sha256("".join(lines).encode()).hexdigest() if lines else None,
        "weights_sha256": jobs.rules_sha256(),  # the rules in use: the shipped file, or this install's own
        "layers_check": (f"python3 -c \"import hashlib, json; m = json.load(open('{folder}/manifest.json')); print(hashlib.sha256(''.join("
                         "sorted(x['name'] + ' ' + str(x.get('sha256')) + chr(10) for x in m['layers'])).encode()).hexdigest())\""),
        "command": f"snpscore annotate my_snps.vcf.gz --release {folder} --trait all -o my_snps.tsv",
        "keep_hours": jobs.keep_text(), "local": local, "version": None if version == "unknown" else version,
        "source": f"https://github.com/garethgillard/salmo-snp/archive/{'main' if version == 'unknown' else 'v' + version}.zip",
        "data_url": serve.DATA_URL})


def state_palette(request):
    """/snp/colours/?name=portal|aquafaang: remember the viewer's chromatin-state palette in a cookie (palette.COOKIE) and
    go back to the page the link was on (its same-site Referer, so no URL travels in the query), else the landing page."""
    back = request.META.get("HTTP_REFERER", "")
    if not url_has_allowed_host_and_scheme(back, {request.get_host()}, request.is_secure()):
        back = reverse("snpportal:upload")
    response = redirect(back)
    name = request.GET.get("name")
    if name in palette.STATE_PALETTES:
        response.set_cookie(palette.COOKIE, name, max_age=365 * 86400, samesite="Lax", httponly=True, secure=request.is_secure(),
                            path=jobs.cookie_path())
    return response


def choose_species(request):
    """POST /snp/species/ (the species bar): remember the species in a cookie and open its Score page. New lists are
    then scored against that species' release; results, panels and saved projects keep their own."""
    key = request.POST.get("species") if request.method == "POST" else None
    response = redirect(reverse("snpportal:upload"))
    if key in jobs.species_releases():
        response.set_cookie(jobs.SPECIES_COOKIE, key, max_age=365 * 86400, samesite="Lax", httponly=True, path=jobs.cookie_path())
    return response


def releases(request):
    """/snp/releases/ (I17, local installs): the releases this computer holds, which one new work uses, and a switch.
    Results, Design panels and saved versions keep reading the release they were made with."""
    if not jobs.local():
        from django.http import Http404
        raise Http404("One release on a server")
    if request.method == "POST":
        jobs.choose(request.POST.get("version") or None)
        chosen = jobs.chosen()
        if chosen is not None and int(jobs.setting("SNPPORTAL_WORKERS", 1)):  # its public pool, in the background (not in
            # tests, which run inline): the Overview leaves the comparison out until it is there
            import threading
            threading.Thread(target=serve.ensure_pool, args=(chosen,), daemon=True).start()
        return redirect(reverse("snpportal:releases"))
    from snpscore.annotate import genome_location
    from snpscore.pool import stale
    using = jobs.chosen() or jobs.installed()[next(iter(jobs.installed()))]
    rows = []
    for version, folder in jobs.installed().items():
        m = jobs.manifest(folder)
        where = genome_location(m) or ""
        rows.append({"version": version, "assembly": m.get("assembly") or "Ssal_v3.1", "created": m.get("created"),
                     "layers": len(m.get("layers") or []), "genome": "on this computer" if where and not where.startswith("http") else
                     "read from salmobase" if where else "none", "pool": not stale(folder), "using": folder == using,
                     "expected": version in serve.RELEASES.values(), "species": jobs.species(folder)["name"]})
    return render(request, "snpportal/releases.html", {"nav": "", "title": "Releases", "rows": rows,
                                                       "meta": "Data releases on this computer"})
