"""The locus figure (single SVG), evidence card and variant page (P4.4a); the locus browser page is browser.py.

- /snp/locus/svg/?r=25:28980000-29010000[&trait=][&assay=ATAC|H3K27ac|H3K4me3][&hmm=1][&scale=track][&key=<job>[&row=]]
  is the locus figure as one SVG file (&download=pdf: as a PDF, the browser's download without JavaScript); htmx swaps
  of #locus-view (HX-Target) get the browser page's fragment instead.
- POST /snp/locus/pdf/?r=...[&key=]: the browser's download (G, 2026-11-28): portal.js sends the tracks as they are shown
  (one SVG of every open row, the marker line included); this adds a title and the provenance and returns a PDF.
- Signal and ChromHMM come from tracks.yaml through lib.locus on a fixed public tile grid, cached in the Django
  cache 'snpportal_tiles' (if configured) or a LocMemCache of 5,000 entries. Views opened from a job (key=) only read
  that cache: their tiles would record, for days, where the job's SNPs are.
- The evidence card is addressed by job and row, so its URLs carry no coordinates; its locus view (the robust ATAC
  peaks around the SNP) is drawn inline.
- /snp/variant/<chrom>-<pos>[-ref-alt]/ annotates one position against the release on the fly, without a job."""
from __future__ import annotations

import re
import time
import uuid
from html import escape
from urllib.parse import urlencode

from django.conf import settings
from django.core.cache import caches
from django.core.cache.backends.locmem import LocMemCache
from django.http import Http404, HttpResponse, HttpResponseBadRequest, HttpResponseNotAllowed
from django.shortcuts import redirect, render
from django.template import engines
from django.urls import reverse
from django.utils.safestring import mark_safe

import snpscore
from snpscore import motif as sm
from snpscore.annotate import genome_location
from snpscore.fasta import Fasta
from snpscore.formats import lit, q as ident
from snpscore.score import CHROMATIN_CONDITIONS, NOT_CONDITIONS, preset_conditions

from . import explore, figures, jobs, locus_svg, palette, results, search
from .lib import locus as sl
from .lib import panel as snp_panel
from .lib import tracks as st
from .views import finished, private

DEFAULT_WIDTH = 20_000  # a single position (a card's SNP) opens this wide: the card's mini browser (+- MINI_FLANK), larger
DEFAULT_REGION = "25:28985000-29010000"  # the locus browser opens here (vgll3) when no region is given
FULL = {"published", "molqtl", "regbuild", "gerp", "variants", "signal", "snps"}  # the locus browser's optional lanes
REGION_LANES = {"published", "gerp"}  # the regional association plot (its association lane is drawn on top)
MINI_FLANK = 10_000  # the card's mini locus browser: the SNP +- this
COMPACT_WIDTH = 640  # the landing figure: about the width it is shown at (no shrunk text)
ASSAYS = ("ATAC", "H3K27ac", "H3K4me3")
MAX_SNPS = 5_000  # user SNPs drawn per view
VARIANT = re.compile(r"^(\w{1,40})-(\d{1,10})(?:-([ACGTNacgtn]{1,50})-([ACGTNacgtn]{1,50}))?$")
JBROWSE = ("https://salmobase.org/jbrowse/?assembly=Ssal_v3.1&loc={chrom}:{start}..{end}"
           "&tracks=Ssal_v3.1-Ensembl-FeatureTrack,Ssal_v3.1-NCBI-FeatureTrack")
ENSEMBL = "https://www.ensembl.org/Salmo_salar/Location/View?r={chrom}:{start}-{end}"
NCBI_GENE = "https://www.ncbi.nlm.nih.gov/gene/{}"  # NCBI RefSeq genes and isoforms link to their gene there
MOLQTL_KINDS = {"e": "eQTL (gene expression)", "ca": "caQTL (chromatin accessibility)"}
MOLQTL = re.compile(r"^(\w+) (ca|e) (\S+) \(BF ([^,]+), pi ([^)]+)\)$")  # one feature of molqtl_features
_TILES = LocMemCache("snpportal-tiles", {"TIMEOUT": 7 * 86400, "OPTIONS": {"MAX_ENTRIES": 5000}})
_fragment = []


def tile_cache(read_only=False):
    """The Django cache 'snpportal_tiles' when settings.CACHES has it, else a process-local LocMemCache (5,000 tiles);
    read_only: a view of it that never stores a tile."""
    cache = caches["snpportal_tiles"] if "snpportal_tiles" in getattr(settings, "CACHES", {}) else _TILES
    return ReadOnly(cache) if read_only else cache


class ReadOnly:
    """A tile cache that reads tiles others stored and stores none."""

    def __init__(self, cache):
        self.cache = cache

    def get_many(self, keys):
        return self.cache.get_many(keys)

    def set_many(self, values):
        pass


def fragment():
    """A layout with only the 'main' block, so locus.html renders the part that htmx swaps."""
    if not _fragment:
        _fragment.append(engines["django"].from_string("{% block main %}{% endblock main %}").template)
    return _fragment[0]


def registry():
    """tracks.yaml of the release, or SNPPORTAL_TRACKS (a file) when set; None when there is none."""
    try:
        return st.load_tracks(jobs.setting("SNPPORTAL_TRACKS", None) or jobs.release())
    except (OSError, ValueError):
        return None


def synthetic_track(t):
    return "SYNTHETIC" in (t.get("url", "") + t.get("source", "") + t.get("id", ""))


def pick_tracks(cfg, trait, assay):
    """At most defaults.max_rows (8) tracks of one assay (replicate R1) for the preset's conditions: tracks.yaml
    defaults.presets[trait] if listed, else the preset's weights.yaml condition prefixes (PROVISIONAL)."""
    d = cfg.get("defaults", {})
    conditions = d.get("presets", {}).get(trait)
    if conditions is None:
        conditions = ((jobs.weights() or {}).get("presets") or {}).get(trait)
    return st.select(cfg, assay, conditions or None, d.get("replicate", "R1"), d.get("max_rows", 8))


def region_text(chrom, start, end, commas=False):
    """'25:28980000-29010000' (1-based, for URLs) from BED coordinates; with commas for people."""
    return f"{chrom}:{start + 1:,}-{end:,}" if commas else f"{chrom}:{start + 1}-{end}"


# ---- view state from whitelisted URL parameters ----

def view_state(request):
    """{chrom, start, end (BED), trait, assay, hmm, scale, key, row, error, too_wide, mark, compact} from ?r= (also
    ?region= or ?chrom=&start=&end=, 1-based), or the SNP in ?key=&row=."""
    g = request.GET
    s = {"trait": "all", "assay": g.get("assay") if g.get("assay") in ASSAYS else "ATAC",  # tiers: always all 27 conditions
         "hmm": g.get("hmm") == "1", "scale": "track" if g.get("scale") == "track" else "shared", "key": None, "row": None,
         "chrom": None, "error": None, "too_wide": False, "compact": g.get("compact") == "1",
         "mark": int(g["mark"]) if g.get("mark", "").isdecimal() else None, "gwas": {}}
    if g.get("key"):
        try:
            finished(g["key"])
        except (ValueError, Http404):
            raise Http404("Result not found or expired") from None
        s["key"] = str(uuid.UUID(g["key"]))  # canonical, as URLs spell it
        s["row"] = int(g["row"]) if g.get("row", "").isdecimal() else None
        s["gwas"] = results.gwas_settings(request)  # a GWAS job's fine-mapping settings, kept by every link
    text = g.get("r") or g.get("region") or (f"{g['chrom']}:{g.get('start', '')}-{g.get('end', '')}" if g.get("chrom") else "")
    try:
        if text:
            chrom, start, end = sl.parse_region(text[:200], jobs.release())
        elif s["key"] and s["row"] is not None:
            con, types = results.open_result(request, s["key"])[:2]
            last = '"end"' if results.is_sv(types) else "pos"
            hit = con.execute(f"SELECT chrom, pos, {last} FROM v WHERE file_row_number = ?", [s["row"]]).fetchone()
            if hit is None:
                raise Http404("No such SNP")
            chrom, start, end = hit[0], hit[1] - 1, hit[2]
            if end - start > 1:  # an SV: its span and a margin, or its first breakpoint when wider than the browser shows
                pad = max(MINI_FLANK, (end - start) // 10)
                start, end = (max(0, start - pad), end + pad) if end - start + 2 * pad <= sl.MAX_WINDOW else (max(0, start - DEFAULT_WIDTH // 2), start + DEFAULT_WIDTH // 2)
            s["mark"] = hit[1]
        else:
            chrom, start, end = sl.parse_region(jobs.species()["example"].get("region") or DEFAULT_REGION, jobs.release())
    except ValueError as e:
        s["error"] = str(e)
        return s
    size = (jobs.manifest().get("chrom_sizes") or {}).get(chrom)
    if end - start == 1:
        start, end = sl.clamp(start, end, size, DEFAULT_WIDTH)
    start, end = sl.clamp(start, end, size)
    s.update(chrom=chrom, start=start, end=end, size=size, too_wide=end - start > sl.MAX_WINDOW)
    return s


def query(s, **changes):
    """URL parameters of the view s, with changes (start/end in BED coordinates)."""
    start, end = changes.pop("start", s["start"]), changes.pop("end", s["end"])
    params = {"r": region_text(s["chrom"], start, end), "trait": s["trait"], "assay": s["assay"],
              "hmm": "1" if s["hmm"] else "", "scale": "track" if s["scale"] == "track" else "", "key": s["key"] or "",
              **s.get("gwas", {})}
    params.update(changes)
    return urlencode({k: v for k, v in params.items() if v not in ("", None, "all", "ATAC")})


# ---- the figure ----

def user_snps(request, s, link=True):
    """The job's SNPs in the window, with tiers for the preset; drawn at render time, never cached."""
    if not s["key"]:
        return []
    con, types = results.open_result(request, s["key"])[:2]
    optional = ", ".join(c if c in types else f"NULL AS {c}" for c in ("id", "ref", "alt"))  # lists may lack them
    terms = "tier_terms" if "tier_terms" in types else "NULL"
    sv = results.is_sv(types)  # SVs: those that overlap the window, drawn over their span
    rows = con.execute(f"""SELECT file_row_number, {optional}, pos, {'"end", svtype' if sv else 'NULL, NULL'}, tier, tier_score,
                                  tier_evidence, {terms} FROM v
                           WHERE chrom = ? AND {'pos <= ? AND "end" > ?' if sv else 'pos <= ? AND pos > ?'}
                           ORDER BY tier NULLS LAST, pos LIMIT {MAX_SNPS}""", [s["chrom"], s["end"], s["start"]]).fetchall()
    out = []
    for row, sid, ref, alt, pos, end, kind, tier, score, evidence, fired in rows:
        evidence = results.evidence_text(evidence, fired)
        alleles = f" {ref}>{alt}" if ref else f" {kind or 'SV'}" if end is not None else ""
        where = f"{pos:,}-{end:,}" if end is not None else f"{pos:,}"
        out.append({"row": row, "pos": pos, "end": end, "id": sid, "tier": tier, "tier_score": score,
                    "title": f"{sid or '(no id)'} · {s['chrom']}:{where}{alleles} · score {score}: {evidence or 'no evidence'}",
                    "url": f"{reverse('snpportal:card', args=[s['key'], row])}?{urlencode({'trait': s['trait'], **s.get('gwas', {})})}" if link else None})
    return out


def molqtl_rows(chrom, start, end):
    """molQTL leads (molqtl.parquet) in a window, BED coordinates: [{pos, tissues, kinds, best_bf, title}]."""
    path = jobs.release() / "molqtl.parquet"
    if not path.exists():
        return []
    rows = jobs.connect([jobs.release()]).execute(
        f"SELECT \"end\", ref, alt, tissues, kinds, best_bf, features FROM read_parquet({lit(path)}) "
        "WHERE chrom = ? AND \"end\" > ? AND \"end\" <= ? ORDER BY \"end\"", [chrom, start, end]).fetchall()
    return [{"pos": pos, "tissues": tissues, "kinds": kinds, "best_bf": bf,
             "title": f"{chrom}:{pos:,} {ref}>{alt} · molQTL lead (nf-RASQUAL, 12 fish): {features}"}
            for pos, ref, alt, tissues, kinds, bf, features in rows]


def score_rows(chrom, start, end, limit=20000):
    """{model name: {label, short, group, layer, sites: [(pos, ref, alt, score, percentile, effect, pvalue, in_peak)],
    up, down, reference, log2}} of the release's score models (jobs.score_models: a layer of its own, or each model of a
    set such as the 14 ChromBPNet models) in a window, in the models' order. effect is the signed effect of the alt allele,
    pvalue its p-value and in_peak whether the SNP lies in the model's own training peaks, None in a layer without them;
    up, down and reference are the layer's words; log2: its effect is a log2 fold change."""
    out, con, columns = {}, None, {}
    for m in jobs.score_models():
        path = jobs.release() / m["file"]
        if not path.exists():
            continue
        con = con or jobs.connect([jobs.release()])
        if path not in columns:
            columns[path] = {r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet({lit(path)})").fetchall()}

        def col(c, kind="DOUBLE"):  # a set's values are decimals: read as doubles, as annotate does
            return f"{ident(m['prefix'] + c)}::{kind}" if m["prefix"] + c in columns[path] else f"NULL::{kind}"
        sites = con.execute(
            f"SELECT \"end\", ref, alt, {col('score')}, {col('percentile')}, {col('effect')}, {col('pvalue')}, "
            f"{col('in_peak', 'BOOLEAN')} FROM read_parquet({lit(path)}) "
            f"WHERE chrom = ? AND \"end\" > ? AND \"end\" <= ? ORDER BY \"end\" LIMIT {int(limit)}", [chrom, start, end]).fetchall()
        out[m["name"]] = {**{k: m[k] for k in ("label", "short", "group", "layer", "up", "down", "reference", "log2")}, "sites": sites}
    return out


def lanes(chrom, start, end):
    """lib.locus lanes plus the evidence kind of each published association, the molQTL leads and the variant scores."""
    data = sl.locus(jobs.release(), chrom, start, end)
    names = explore.aliases()
    for g in data.get("genes", []):  # one label per gene everywhere: the catalogue's name for genes Ensembl leaves unnamed
        if not g.get("name") and g.get("id") in names:
            g["label"] = names[g["id"]]
    for k in data.get("known", []):
        k["kind"] = explore.evidence_kind(k)
    data["molqtl"] = molqtl_rows(chrom, start, end)
    data["scores"] = score_rows(chrom, start, end)
    return data


def draw(request, s, download=False, show=FULL):
    """(svg, notes, synthetic) for the view s. `show`: the optional lanes (FULL or REGION_LANES); outside
    the locus browser only the trait's chromatin rows are drawn (all of them for 'all'). On screen the figure carries no
    title or provenance lines (the page has them; a download keeps them)."""
    info = jobs.release_info()
    data = lanes(s["chrom"], s["start"], s["end"])
    weights = jobs.weights()
    chosen = set(preset_conditions(weights, [f"chromatin_{c}" for c in data["conditions"]], s["trait"])[0]) if weights else set()
    if show is not FULL and chosen:
        data["conditions"] = [c for c in data["conditions"] if c in chosen]
    notes, synthetic = [], bool(info.get("synthetic"))
    cfg, width = registry(), s["end"] - s["start"]
    signal = hmm = None
    deadline = float(jobs.setting("SNPPORTAL_SIGNAL_DEADLINE", 4.0))
    prefix = f"snpportal:{(info.get('sha256') or 'release')[:12]}"
    tiles = tile_cache(read_only=bool(s["key"]))  # a view opened from a job may centre on one of its SNPs
    live = "signal" in show  # live salmobase rows: the locus browser only
    if live and cfg is None:
        notes.append("This release lists no signal tracks, so no signal rows are shown.")
    elif live and width > sl.MAX_SIGNAL:
        signal = {"title": f"{s['assay']} signal", "rows": [], "note": f"Zoom in to {sl.MAX_SIGNAL // 1000} kb or less to see signal"}
    elif live:
        picked, t0 = pick_tracks(cfg, s["trait"], s["assay"]), time.monotonic()
        read = sl.signal(picked, s["chrom"], s["start"], s["end"], tiles, prefix, deadline)
        rows = [{"track": t, "values": v, "label": " ".join(locus_svg.condition_label(t["condition"])) + f" {t.get('replicate') or ''}"
                 + (" SYNTHETIC" if synthetic_track(t) else "")} for t, v in zip(picked, read["values"])]
        signal = {"title": f"{s['assay']} signal", "subtitle": "salmobase, live", "rows": rows, "start": read["start"],
                  "rung": read["rung"], "scale": s["scale"],
                  "note": "" if picked else f"No {s['assay']} tracks for these conditions"}
        synthetic = synthetic or any(synthetic_track(t) for t in picked)
        failed = sum(r["values"] is None for r in rows)
        if failed:
            notes.append(f"{failed} of {len(rows)} signal rows are unavailable: salmobase did not answer within {deadline:g} s. "
                         "Reload to try again; signal is never filled in.")
        if s["hmm"]:
            by_condition = {t["condition"]: t for t in cfg.get("chromhmm", [])}
            have = [by_condition[c] for c in data["conditions"] if c in by_condition]
            left = max(1.0, deadline - (time.monotonic() - t0))  # signal and segments share the deadline
            found = dict(zip([t["condition"] for t in have], sl.segments(have, s["chrom"], s["start"], s["end"], tiles, prefix, left)))
            hmm = [{"condition": c, "segments": found.get(c)} for c in data["conditions"]]
            synthetic = synthetic or any(synthetic_track(t) for t in have)
            if any(r["segments"] is None for r in hmm):
                notes.append("ChromHMM segmentation is unavailable for some conditions (hatched rows).")
    if live and s["hmm"] and width > sl.MAX_SIGNAL:
        notes.append(f"ChromHMM segmentation is read in windows up to {sl.MAX_SIGNAL // 1000} kb; showing states in peaks.")
    gwas = None
    if s["key"]:
        from . import association  # a GWAS job draws its association lane instead of the tier lollipops (P7.3)
        job = jobs.read(s["key"])
        synthetic = synthetic or bool(job.get("synthetic_input") or job.get("synthetic_layers"))
        gwas = association.browser_lane(request, s["key"], s["chrom"], s["start"], s["end"], link=not download)
    snps = [] if gwas or "snps" not in show else user_snps(request, s, link=not download)
    caption = provenance(info, cfg)
    title = f"Chromosome {s['chrom']}: {s['start'] + 1:,}-{s['end']:,} ({locus_svg.fmt_bp(width)})"
    svg = locus_svg.locus(
        data, title=title, caption=caption if download else "", desc=f"{title}. {caption}", snps=snps,
        snp_note="colour and height = score" if snps else "", signal=signal, hmm=hmm, chosen=chosen, mark=s["mark"],
        gene_url=None if download else (lambda gid: reverse("snpportal:gene", args=[gid])), compact=s["compact"],
        ncbi=sl.ncbi_genes(jobs.release(), s["chrom"], s["start"], s["end"]), ncbi_url=None if download else NCBI_GENE.format,
        width=COMPACT_WIDTH if s["compact"] else locus_svg.WIDTH, gutter=118 if s["compact"] else locus_svg.GUTTER, synthetic=synthetic,
        gwas=gwas, lanes=None if show is FULL else show, heading=download)
    return svg, notes, synthetic


def provenance(info, cfg):
    when = (cfg or {}).get("generated")
    return (f"salmobase functional SNP portal · release {info['version']} ({info['assembly']}) · manifest sha256 "
            f"{(info.get('sha256') or '')[:12]} · Ensembl 116, AQUA-FAANG, Ensembl Compara GERP, 504-fish panel variants, "
            "nf-RASQUAL molQTL, published associations (catalog/known_loci.tsv)\n"
            f"Signal read live from salmobase.org bigWigs listed in tracks.yaml{f' ({when})' if when else ''}; default "
            "track sets and score weights are PROVISIONAL.")


PDF_MAX_MB = 30  # the tracks as shown, as SVG: about 1 MB for a 25 kb window with every group open


def _pdf_response(svg, s):
    from .lib import pdf
    response = HttpResponse(pdf.convert(svg, title=f"Locus {s['chrom']}:{s['start'] + 1:,}-{s['end']:,}"), content_type="application/pdf")
    response["Content-Disposition"] = f'attachment; filename="locus_{s["chrom"]}_{s["start"] + 1}_{s["end"]}.pdf"'
    return response


@private
def locus_pdf(request):
    """POST (portal.js): the Locus browser's tracks as shown, one SVG file `svg`, with ?r= and ?key= naming the view; the
    PDF has a title, the tracks and the provenance (SYNTHETIC when the view is). The SVG's <title>s are left out."""
    if request.method != "POST":
        return HttpResponseNotAllowed(["POST"])
    s = view_state(request)
    upload = request.FILES.get("svg")
    if not s["chrom"] or s["too_wide"] or upload is None or upload.size > PDF_MAX_MB * 1_000_000:
        return HttpResponseBadRequest("no tracks to print")
    try:
        tracks = re.sub(r"<title>.*?</title>", "", upload.read().decode("utf-8"), flags=re.S)
    except UnicodeDecodeError:
        return HttpResponseBadRequest("not an SVG")
    size = re.match(r'\s*<svg\b[^>]*?\swidth="([\d.]+)"[^>]*?\sheight="([\d.]+)"', tracks)
    if not size:
        return HttpResponseBadRequest("not an SVG")
    w, h = float(size.group(1)), float(size.group(2))
    info, synthetic = jobs.release_info(), bool(jobs.release_info().get("synthetic"))
    if s["key"]:
        job = jobs.read(s["key"]) or {}
        synthetic = synthetic or bool(job.get("synthetic_input") or job.get("synthetic_layers"))
    width = s["end"] - s["start"]
    title = f"Chromosome {s['chrom']}: {s['start'] + 1:,}-{s['end']:,} ({locus_svg.fmt_bp(width)})" + (" · SYNTHETIC data" if synthetic else "")
    lines = provenance(info, registry()).split("\n") + [f"Locus browser, as shown on {jobs.utc()}"]
    out_w, out_h = max(w, 900), 34 + h + 16 * len(lines) + 12
    caption = "".join(f'<text x="8" y="{34 + h + 18 + 16 * i:.0f}" font-size="11" fill="{palette.GREY[700]}">{escape(t)}</text>'
                      for i, t in enumerate(lines))
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{out_w:.0f}" height="{out_h:.0f}" viewBox="0 0 {out_w:.0f} {out_h:.0f}">'
           f'<rect width="{out_w:.0f}" height="{out_h:.0f}" fill="{palette.WHITE}"/>'
           f'<text x="8" y="20" font-size="15" font-weight="600" fill="{palette.GREY[900]}">{escape(title)}</text>'
           + re.sub(r"^\s*<svg\b", '<svg x="0" y="30"', tracks, count=1) + caption + "</svg>")
    for pattern, replacement in jobs.wording():  # another species' words, as its pages have them
        svg = pattern.sub(lambda _m, r=replacement: r, svg)
    try:
        return _pdf_response(svg, s)
    except ValueError:
        return HttpResponseBadRequest("not an SVG this converts")


@private
def locus_svg_view(request):
    """htmx swaps of #locus-view get that fragment; anything else the standalone SVG (?download=1 as an attachment,
    ?download=pdf as a PDF)."""
    s = view_state(request)
    if request.headers.get("HX-Target") == "locus-view":
        from . import browser  # browser imports this module
        return render(request, "snpportal/locus.html", browser.context(request, s, fragment()))
    if not s["chrom"] or s["too_wide"]:
        message = s["error"] or ("Zoom in: the window is wider than 2 Mb" if s["too_wide"] else "Choose a region, e.g. 25:28,980,000-29,010,000")
        return HttpResponse(figures.placeholder(900, 120, "Locus browser", message), content_type="image/svg+xml")
    svg = draw(request, s, download=bool(request.GET.get("download")), show=FULL)[0]
    if request.GET.get("download") == "pdf":
        for pattern, replacement in jobs.wording():
            svg = pattern.sub(lambda _m, r=replacement: r, svg)
        return _pdf_response(svg, s)
    response = HttpResponse(svg, content_type="image/svg+xml")
    if request.GET.get("download"):
        response["Content-Disposition"] = f'attachment; filename="locus_{s["chrom"]}_{s["start"] + 1}_{s["end"]}.svg"'
    return response


# ---- evidence card and variant page ----

TIPS = {"LORe region": "region where the duplicated chromosomes still pair; probes may cross-hybridise",
        "A/T or C/G SNP": "strand-ambiguous; needs care on arrays"}


_MOTIFS, _FASTA = {}, {}  # the release's motif matrices and genome reader, kept per process


def motif_layer():
    """The release's motif layer (its p_value, min_delta and meme file), or None."""
    return next((l for l in jobs.manifest().get("layers", []) if l.get("format") == "motif_effects"), None)


def reference(chrom, start, end):
    """The genome's bases chrom:start-end (BED coordinates, upper case), or '' without a genome."""
    location = genome_location(jobs.manifest())
    if not location:
        return ""
    if location not in _FASTA:
        _FASTA.clear()
        _FASTA[location] = Fasta(location)
    return _FASTA[location].fetch(chrom, start, end).upper()


def motif_hits(chrom, pos, ref, alt, top=3):
    """(hits, window, w) for a SNP: the motifs its alleles change by the release's rule (snpscore.motif.hits, largest
    change first, at most `top`) in its reference window, the SNP at index w; ([], None, 0) without a motif layer, a
    genome or single-base alleles."""
    layer = motif_layer()
    meme = layer and jobs.release() / layer.get("meme", "motif.meme")
    location = genome_location(jobs.manifest())
    if not (layer and meme.exists() and location and ref and alt and len(ref) == len(alt) == 1):
        return [], None, 0
    key = (str(meme), meme.stat().st_mtime, layer.get("p_value"))
    if key not in _MOTIFS:
        _MOTIFS.clear()
        _MOTIFS[key] = sm.matrices(meme, layer.get("p_value", sm.P_VALUE))
    if location not in _FASTA:
        _FASTA.clear()
        _FASTA[location] = Fasta(location)
    motifs = _MOTIFS[key]
    w = sm.flank(motifs)
    seq = _FASTA[location].fetch(chrom, pos - 1 - w, pos + w).upper()
    return sm.hits(seq, w, ref.upper(), alt.upper(), motifs, layer.get("min_delta", sm.MIN_DELTA))[:top], seq, w


def evidence(snp, weights, trait, synthetic=False, snps=()):
    """The evidence card for one annotated row (a dict of its columns), each part only when its columns exist: the key
    facts and the caveats; the score breakdown; the functional evidence at the locus (a mini locus browser with the
    job's `snps` in its window and the SNP's peak per condition, or one line when no condition has a peak;
    molQTL); as a marker (assay, flank, duplicates); context (known association; expression, the user's own
    columns and details closed). Shared by the job card and the variant page."""
    chrom, pos = snp.get("chrom"), snp.get("pos")
    ref, alt = snp.get("ref"), snp.get("alt")
    end = snp.get("end") if results.is_sv(snp) else None  # a structural variant: pos..end
    spec = f"{chrom}-{pos}" + (f"-{ref}-{alt}" if ref and alt else "")
    ev = {"trait": trait, "title": snp.get("id") or f"{chrom}:{pos:,}", "position": f"{chrom}:{pos}",
          "alleles": f"{ref}>{alt}" if ref and alt else "", "spec": spec, "synthetic": synthetic, "tier": snp.get("tier"),
          "score": snp.get("tier_score"), "samples": results.SAMPLES, "sv": bool(end),
          "place": f"{chrom}:{pos:,}"}  # the card's heading: where it is, with thousands separators
    if end:
        ev.update(title=snp.get("id") or f"{chrom}:{pos:,}-{end:,}", position=f"{chrom}:{pos}-{end}", spec=f"{chrom}:{pos}-{end}",
                  alleles=results.sv_size(snp.get)[0], place=f"{chrom}:{pos:,}–{end:,}")
    ev["terms"] = results.tier_parts(snp.get) or None  # 'Missense p.Thr46Met (...)', 3; the blocks' hover text
    states = {c[len("chromatin_"):]: snp[c] for c in snp if c.startswith("chromatin_") and c not in NOT_CONDITIONS}
    data = None  # the mini browser's lanes, when there is a chromatin layer
    chosen = set((weights or {}).get("conditions") or ())  # the conditions the job's rules count, outlined (none: all count)
    if weights and "tier_terms" in snp:
        ev["blocks"] = mark_safe(locus_svg.score_blocks(score_parts(snp, states, chosen, weights), weights["tiers"], snp.get("tier_score") or 0,
                                                        synthetic))
    if states:
        tiles = locus_svg.chromatin_grid(states, chosen, bool(snp.get("blacklist")), synthetic, legend=False) if any(states.values()) else None
        if not tiles:
            ev["no_peak"] = (results.NO_PEAK if len(states) == len(CHROMATIN_CONDITIONS) else
                             f"No AQUA-FAANG peak in the {len(states)} conditions sampled.")
        window = sv_window(pos, end) if end else mini_window(pos)
        if window[1] - window[0] <= sl.MAX_WINDOW:
            data = lanes(chrom, *window)
            ev["mini"] = mark_safe(locus_svg.mini_browser(data, pos, snps, lambda gid: reverse("snpportal:gene", args=[gid]), synthetic,
                                                          tiles=tiles, end=end))
        else:  # wider than the lanes are drawn: the tiles alone (open the browser at its first breakpoint)
            ev["mini"] = mark_safe(tiles) if tiles else None
            ev["too_wide"] = f"The SV spans {locus_svg.fmt_bp(end - pos + 1)}: the locus browser opens at its first breakpoint."
    if snp.get("motif_changed"):  # the card's TF motifs section: the logos and both alleles' scores
        hits, seq, w = motif_hits(chrom, pos, ref, alt)
        if hits:
            body, pw, ph, _ = locus_svg.motif_logos(hits, seq, w, ref.upper(), alt.upper(), row=64)  # tall logos on the card
            more = (snp.get("motif_n") or len(hits)) - len(hits)
            ev["motifs"] = {"svg": mark_safe(figures.svg(pw, ph, "TF motifs the SNP changes", f"{len(hits)} JASPAR 2024 motifs whose match "
                                                         f"one allele makes and the other breaks: {snp.get('motif_tfs')}", body, synthetic)),
                            "more": more}
    if snp.get("gene_id"):
        ev["gene"] = gene_context(snp)
    expression = {c[len("expression_"):]: snp[c] for c in snp if c.startswith("expression_")}
    if any(v is not None for v in expression.values()):
        ev["expression"] = mark_safe(locus_svg.expression_bars(expression, synthetic))
    if snp.get("known_locus"):
        ev["known"] = known(snp)
    if snp.get("molqtl"):
        ev["molqtl"] = molqtl(snp)
    if snp.get("assay_status"):
        cfg = (weights or {}).get("assay") or {}
        reasons = [r for r in (snp.get("assay_reasons") or "").split("; ") if r]
        icon, cls = results.ASSAY.get(snp["assay_status"], ("?", "not_checked"))
        gc, (lo, hi) = snp.get("assay_gc"), cfg.get("gc", [0.3, 0.7])
        variants = {v["pos"]: v for v in (data or {}).get("variants", [])}
        ev["assay"] = {"status": snp["assay_status"].replace("_", " "), "icon": icon, "cls": cls, "all": "; ".join(map(results.reason_text, reasons)),
                       "reasons": "; ".join(results.reason_text(r) for r in reasons if not r.startswith(ELSEWHERE)),  # not shown elsewhere
                       "flank": snp.get("assay_flank"), "flank_parts": flank_parts(snp.get("assay_flank"), pos, variants, cfg.get("max_homopolymer", 6)),
                       "gc": None if gc is None else (f"GC {gc:.0%}", "" if lo <= gc <= hi else "warn",
                                                     f"GC share of the flanks; {lo:.0%}–{hi:.0%} passes (provisional)")}
    min_maf = float(snp_panel.settings(weights)["min_maf"])
    if snp.get("public_af"):
        maf = snp.get("public_af_maf")
        ev["maf"] = {"value": _fmt(maf), "fish": snp.get("public_af_ns") or 504, "low": maf is not None and maf < min_maf,
                     "min": f"{min_maf:g}", "tip": explore.layer("public_af").get("population") or ""}
    elif "public_af" in snp:  # 'other': the panel has a different variant at this position (no MAF for these alleles)
        ev["maf"] = {"value": None, "other": snp.get("public_af_alleles") == "other"}
    ev["duplicates"] = duplicates(snp)
    ev["marker"] = marker_chips(snp, ev)
    ev["facts"] = facts(snp, ev, states, chosen, set((weights or {}).get("active_states", [])))
    ev["effects"] = effect_rows(snp, weights)
    ev["shown_only"] = any(f[3] in SHOWN_ONLY for f in ev["facts"])
    ev["caveats"] = caveats(snp, ev)
    ev["details"] = details(snp)
    ev["yours"] = [(c[3:], v) for c, v in snp.items() if c.startswith("in_")]  # the user's own columns, original names
    a, b = (pos, min(end, pos + 999_999)) if end else (max(1, pos - 100), pos + 100)  # Ensembl draws up to 1 Mb
    ev["links"] = [("Ensembl", ENSEMBL.format(chrom=chrom, start=a, end=b)),
                   ("salmobase JBrowse", JBROWSE.format(chrom=chrom, start=max(1, pos - 1000), end=(end or pos) + 1000))]
    ev["permalink"] = (f"{reverse('snpportal:locus')}?{urlencode({'r': region_text(chrom, *sv_window(pos, end))})}" if end
                       else reverse("snpportal:variant", args=[spec]))
    return ev


SCORE_LABELS = {"active_elsewhere": "active elsewhere", "synonymous": "synonymous", "splice": "splice region",
                "constrained": "conserved", "pike": "aligns to pike", "summit": "ATAC summit"}
CHROMATIN_TERMS = ("active", "active_elsewhere", "weak")  # their blocks say what the chromatin chip would


def score_parts(snp, states=None, chosen=(), weights=None):
    """The evidence terms that count, largest first, for the score blocks: [(label, weight, colour, full text)] with
    labels as short as the key facts' chips: 'active in 5/27' (of the chosen conditions), 'weak in 3/27', 'missense',
    'conserved', '5′ UTR', 'Ensembl enhancer', 'effect' (a predicted allele effect: short enough for a 1-point block);
    the full text (conditions, protein change, the model) on hover. A chromatin block has the colour of its strongest
    state there, as in the tiles; an effect's, the direction of its largest change."""
    g, fired, states = snp.get, snp.get("tier_terms") or [], states or {}
    raw = [x for x in (g("tier_evidence") or "").split("; ") if x]
    raw = raw if len(raw) == len(fired) else [""] * len(fired)
    among = [c for c in states if c in chosen] or list(states)
    out = []
    for (t, r), (text, w) in zip([(t, r) for t, r in zip(fired, raw) if t["weight"]], results.tier_parts(g)):
        k = t["term"]
        effect = effect_colour(snp, k)  # a score layer or set (the ChromBPNet models): None for the other terms
        n = sum(states[c] in (weights or {}).get(f"{k}_states", ()) for c in among)
        label = (f"{k} in {n}/{len(among)}" if k in ("active", "weak") and among else
                 results.CONSEQUENCES.get(g("coding_consequence") or "") or "CDS" if k == "coding" else
                 results.CLASS_LABELS.get(g("region_class")) or "UTR" if k == "utr" else
                 f"Ensembl {(g('regbuild_type') or '').replace('_', ' ')}".strip() if k == "regbuild" else
                 "effect" if effect else SCORE_LABELS.get(k, k))
        kind = (weights or {}).get(f"{'active' if k == 'active_elsewhere' else k}_states", ())
        where = [c for c in states if c not in among] if k == "active_elsewhere" else among
        found = [states[c] for c in where if states[c] in kind] if k in CHROMATIN_TERMS else []
        state = locus_svg.strongest(found) if found else None  # its strongest state, coloured as in the tiles
        tip = (f"{k.replace('_', ' ')}" + (f" ({state.replace('_', ' ')})" if state else "") + f": {conditions_text(r.partition(': ')[2])}"
               if k in CHROMATIN_TERMS and r else text)
        colour = palette.state(state)[0] if state else effect or locus_svg._colour(locus_svg.TERMS.get(k, (palette.GREY[500], k))[0])
        out.append((label, t["weight"], colour, f"{tip} +{w}"))
    return sorted(out, key=lambda p: -p[1])


def effect_colour(snp, term):
    """The colour of a score term's block (a score layer, or a set of models such as the 14 ChromBPNet models): the
    direction of the largest predicted change among its models (palette.EFFECTS: up red, down blue); None for any other
    term."""
    labels = {m["name"]: m["label"] for m in jobs.score_models()}
    scores = [s for s in results.row_scores(snp) if s.get("effect") and (s.get("layer") == term or s.get("label") == labels.get(term))]
    if not scores:
        return None
    return palette.EFFECTS["up" if max(scores, key=lambda s: abs(s["effect"]))["effect"] > 0 else "down"]


def conditions_text(items):
    """'Brain, Liver, embryo (2 stages)' from tier_evidence's tissue and stage list 'Brain,Liver,LateBlastulation,…'."""
    names = [x for x in items.split(",") if x]
    stages = [x for x in names if x in results.STAGES]
    embryo = (["embryo (all stages)" if len(stages) == len(results.STAGES) else f"embryo ({len(stages)} stage{'s' * (len(stages) > 1)})"]
              if stages else [])
    return ", ".join([figures.tissue_name(x) for x in names if x not in results.STAGES] + embryo)


FACT_ORDER = ("gene", "region", "gwas", "known", "chromatin", "summit", "pike", "molqtl", "scores")
SHOWN_ONLY = ("summit", "pike", "molqtl", "scores")  # card.html lists these apart, after the facts: what the rules in use
# leave out (summit, pike where something is constrained, molQTL), and the predicted allele effects, whose block in the
# score says when they count


def chip(text, cls="", tip="", key="", url=None):
    """One key fact: (text, class ok/warn/fail/muted or '', tooltip, group (FACT_ORDER), link or None)."""
    return text, cls, tip, key, url


def ordered(chips):
    """The key facts by group: the SNP (gene, region), then its evidence (GWAS, known locus, chromatin), then what is shown
    apart (summit, pike, molQTL, variant scores).
    How it would work as a marker sits in the As a marker header (marker_chips)."""
    return sorted(chips, key=lambda c: FACT_ORDER.index(c[3]) if c[3] in FACT_ORDER else len(FACT_ORDER))


def facts(snp, ev, states, chosen, active_states):
    """The card's key facts, one chip each (chip()): the gene (the drawer's heading has it), the region where no score
    block says it (its distance outside the gene), chromatin where it didn't score, known locus and molQTL. Job
    cards add a GWAS job's p, beta and PIP (job_card)."""
    out, g = [], snp.get
    fired = {t["term"] for t in g("tier_terms") or [] if t["weight"]}  # what the score blocks already say
    gene = ev.get("gene")
    if gene:
        out.append(chip(gene["label"], "", gene.get("where", ""), "gene"))
    if "region_class" in snp and not fired & {"coding", "synonymous", "splice", "utr"}:
        out.append(chip(results.region_text(g) + (f" · {locus_svg.fmt_bp(g('gene_distance'))} away" if g("gene_distance") else ""), "",
                        results.coding_tip(g) or (gene or {}).get("where", ""), "region"))
    if states and not fired & set(CHROMATIN_TERMS):
        peak = [c for c, s in states.items() if s]
        active = [c for c in peak if states[c] in active_states]
        n = len(states)
        mine = f"; in the chosen conditions: a peak in {len(chosen & set(peak))} of {len(chosen)}, active in {len(chosen & set(active))}" \
            if chosen and len(chosen) < n else ""
        tip = f"A robust ATAC peak in {len(peak)} of {n} conditions, active (Active TSS or enhancer) in {len(active)}{mine}"
        out.append(chip(f"active in {len(active)}/{n}" if active else f"peak in {len(peak)}/{n}, not active" if peak
                        else "no ATAC peak", "" if peak else "muted", tip, "chromatin"))
    summit = results.summit_text(g)
    if summit and "summit" not in fired:  # the nearest ATAC summit: how far, and how strong among its condition's peaks
        text = "ATAC summit " + summit[0] if g("summit_distance") else "at an ATAC summit" + summit[0][len("at the summit"):]
        out.append(chip(text.replace(" · ", ", "), "", summit[1], "summit"))  # the facts line separates facts with dots
    if g("cne") and "constrained" not in fired:  # a pike CNE that the rules in use don't count
        out.append(chip(f"CNE, {g('cne_age')}" if g("cne_age") else "CNE", "", f"In conserved non-coding element {g('cne_id') or ''} of "
                        "northern pike (Baudement et al. 2026), shared back to this clade; not counted by the rules in use", "pike"))
    if g("pike") and "pike" not in fired:
        out.append(chip("aligns to pike", "", "Sequence that aligns to northern pike, the closest relative without the salmonid genome "
                        "duplication (AQUA-FAANG salmon-trout-pike alignment): counted only where nothing is constrained "
                        "(GERP or a CNE)", "pike"))
    if ev.get("known"):
        k = ev["known"]
        out.append(chip(f"★ {k['id']}" if not g("known_locus_dist") and ev.get("sv") else "★ published SNP" if not g("known_locus_dist")
                        else f"★ {k['where'].replace(' away', '')} from {k['id']}", "",
                        f"Known locus {k['id']}" + (f" ({k['trait']})" if k["trait"] else "") + (": inside this SV" if ev.get("sv") and not g("known_locus_dist") else ""),
                        "known"))
    if g("molqtl"):
        out.append(chip("molQTL lead", "", f"{(g('molqtl_tissues') or '').replace(',', ', ')}: not counted unless you give it a weight", "molqtl"))
    for _, group in results.score_groups(results.row_scores(snp)):  # I15: per-variant scores, 'not scored' outside a
        # model's set; a set of models (the 14 ChromBPNet models) in one chip, every model in the Predicted allele effect
        label, text, tip = results.score_text(group[0]) if len(group) == 1 else results.set_text(group, results.family(group))
        out.append(chip(f"{label} {text}".replace(" · ", ", "), "" if any(x["score"] is not None for x in group) else "muted",
                        tip, "scores"))
    return ordered(out)


def effect_rows(snp, weights=None):
    """The card's table of a set's models for this SNP (G, 2026-12-07: all 14 ChromBPNet models on the card, read from
    the release at once; the Predict button runs them for the fold models and the profiles): [{name, family, rows:
    [{group, sep, short, arrow, size, dir, p, sig, rank, in_peak, tip}], rule}] for each set that scored the SNP, the
    rows in the models' order, a thin line above the first of each group (tissues, head kidney, embryo stages); rule: how
    the job's tier rules (`weights`) count the set (results.score_rule)."""
    out = []
    for layer, group in results.score_groups(results.row_scores(snp)):
        if len(group) < 2 or all(x["score"] is None for x in group):
            continue
        rows, above = [], None
        for x in group:
            if x["score"] is None:
                continue
            arrow, size, way = results.change(x)
            top = max(1, round(100 * (1 - x["percentile"]))) if x.get("percentile") is not None else None
            rows.append({"group": x.get("group"), "sep": above is not None and x.get("group") != above, "short": x["short"],
                         "arrow": arrow, "size": size, "dir": "up" if arrow == "↑" else "down" if arrow == "↓" else "none",
                         "p": results.p_text(x["pvalue"]) if x.get("pvalue") is not None else "", "sig": results.significant(x),
                         "rank": f"top {top}%" if top is not None else "", "in_peak": x.get("in_peak"),
                         "tip": f"{x['label']}: the alt allele {way}" + (f", log2 fold change {results.score_number(x['effect'], sign=True)}"
                                                                         if x.get("effect") else "")
                                + (f"; a larger change than at {100 * x['percentile']:.1f}% of {x['reference']}" if x.get("percentile") is not None else "")
                                + (f"; p = {results.p_text(x['pvalue'])} against the model's shuffled null" if x.get("pvalue") is not None else "")
                                + ("; inside the model's own training peaks" if x.get("in_peak") else
                                   "; outside the model's own training peaks, where its predictions mean less" if x.get("in_peak") is False else "")})
            above = x.get("group")
        out.append({"name": layer, "family": results.family(group), "rows": rows, "rule": results.score_rule(weights, layer)})
    return out


def marker_chips(snp, ev):
    """The As a marker header's chips, seen when it is folded: [(text, class, tooltip)]: the assay check, the flanks' GC,
    MAF ('low' below the panel designer's minimum), on the Axiom array, LORe and A/T or C/G."""
    out = []
    if ev.get("assay"):
        a = ev["assay"]
        out.append((f"assay {a['status']}", a["cls"], "Assay design check of the probe flanks" + (f": {a['all']}" if a["all"] else "")))
        if a["gc"]:
            out.append((a["gc"][0], a["gc"][1] or "plain", a["gc"][2]))
    m = ev.get("maf")
    if m and m["value"] is not None:
        out.append((f"MAF {m['value']}" + (" · low" if m["low"] else ""), "warn" if m["low"] else "plain",
                    results.MAF_TIP + (f"; below the panel designer's minimum ({m['min']}, provisional)" if m["low"] else "")))
    elif m:
        out.append(("no public MAF", "not_checked", "Not a site of the 504-fish public panel" if not m.get("other") else
                    "The 504-fish public panel has a different variant at this position"))
    if snp.get("axiom"):
        out.append(("on Axiom array", "ok", f"Probe {snp.get('axiom_probe') or '?'} on the Axiom array genotyped in the Complex Gill "
                    f"Disease study (ENA PRJEB107807): MAF {_fmt(snp.get('axiom_maf'))} in {snp.get('axiom_ns') or '?'} fish"))
    if snp.get("lore"):
        out.append(("LORe", "warn", TIPS["LORe region"]))
    if snp.get("strand_ambiguous"):
        out.append(("A/T or C/G", "warn", TIPS["A/T or C/G SNP"]))
    return out


def gwas_chips(line):
    """A GWAS job's chips from association.snp_line: p, beta (se) and, inside a locus, its PIPs linked to the locus."""
    if not line:
        return []
    out = [chip(f"p {line['p']}", "", "GWAS p value", "gwas")]
    if line.get("beta") is not None:
        out.append(chip(f"β {line['beta']:.3f}" + (f" ({line['se']:.3f})" if line.get("se") is not None else ""), "",
                        "GWAS effect of the alt allele (standard error)", "gwas"))
    if line.get("locus") and line.get("pip_u") is not None:
        out.append(chip(f"PIP {line['pip_u']:.2f} → {line['pip_f']:.2f}", "",
                        f"Locus {line['locus']}: posterior inclusion probability, uniform → functional prior; {line['cs']}; "
                        "one causal variant per locus, no LD", "gwas", line.get("region")))
    elif line.get("locus"):
        out.append(chip(f"locus {line['locus']}", "", "The GWAS locus window this SNP falls in", "gwas", line.get("region")))
    return out


def caveats(snp, ev):
    """What to keep in mind about this SNP's evidence, said once at the top of the card."""
    out = []
    if snp.get("blacklist"):
        out.append("Blacklisted region: no peak here means can’t tell, not inactive.")
    if (ev.get("known") or {}).get("caveat"):
        out.append(f"Known locus {ev['known']['id']}: {ev['known']['caveat'].rstrip('.')}.")
    source = snp.get("position_source")
    if source:
        out.append("Position from its rs ID (EVA release 9), not from your list." if source == "rsid" else
                   f"Position moved from ICSASG_v2 ({source.split(' ', 1)[-1]}) by its rs ID (EVA release 9).")
    if snp.get("ref_check") == "mismatch":
        out.append(f"Your ref allele does not match the Ssal_v3.1 genome (it has {snp.get('genome_base') or '?'}): "
                   "check the assembly and strand.")
    elif snp.get("ref_check") == "strand_flip":
        out.append("Your alleles match the Ssal_v3.1 genome on the other strand.")
    return out


def duplicates(snp):
    """One line on copies of this region elsewhere in the genome (salmon's whole-genome duplication, Ss4R), where probes
    may also bind: {lore (its chromosome pair or ''), gene (the Ss4R copy of its gene), chrom, kind, tip, url (that
    copy in the locus browser)}; None without either."""
    gene = snp.get("ss4r_ohnolog")
    if not snp.get("lore") and not gene:
        return None
    copy = explore.gene_rows([gene]).get(gene) if gene else None
    tips = {"LORe": "LORe: a recent split, so the copies are more similar", "AORe": "AORe: split before the salmonid species"}
    return {"lore": (snp.get("lore_label") or "region") if snp.get("lore") else None, "gene": gene,
            "chrom": snp.get("ss4r_ohnolog_chrom"), "kind": snp.get("ss4r_class"), "tip": tips.get(snp.get("ss4r_class"), ""),
            "url": search.locus_url(copy["chrom"], max(1, copy["start"] + 1 - 5000), copy["end"] + 5000) if copy else None}


IUPAC = {"R": "A/G", "Y": "C/T", "S": "C/G", "W": "A/T", "K": "G/T", "M": "A/C", "B": "C/G/T", "D": "A/G/T", "H": "A/C/T",
         "V": "A/C/G"}
ELSEWHERE = ("GC", "homopolymer", "flank variants", "LORe", "A/T", "blacklisted")  # assay reasons the card shows elsewhere


def flank_parts(flank, pos=None, variants=None, max_run=6):
    """The probe flanks as [(text, kind, tooltip)]: kind 'snp' for the [ref/alt]; 'var' for a public variant in a flank
    (an IUPAC code: its offset from the SNP, alleles and MAF on hover; variants: {pos: lanes() variant}); 'run' for a
    single-base run longer than max_run; 'n' for unknown bases; '' for the rest."""
    if not flank or "[" not in flank:
        return []
    left, rest = flank.split("[", 1)
    allele, right = rest.split("]", 1)
    variants, out = variants or {}, []
    runs = re.compile("|".join(f"{b}{{{max_run + 1},}}" for b in "ACGTacgt"))

    def side(seq, offset):  # offset(i): bp from the SNP of the base at index i
        for m in re.finditer(r"[ACGTacgt]+|[Nn]+|.", seq):
            text = m.group(0)
            if text[0] in "Nn":
                out.append((text, "n", "unknown bases"))
            elif text[0] in "ACGTacgt":
                last = 0
                for r in runs.finditer(text):
                    if r.start() > last:
                        out.append((text[last:r.start()], "", ""))
                    out.append((r.group(0), "run", f"{len(r.group(0))} × {r.group(0)[0].upper()}: longer than {max_run}"))
                    last = r.end()
                if last < len(text):
                    out.append((text[last:], "", ""))
            else:
                d = offset(m.start())
                v = variants.get(pos + d) if pos else None
                out.append((text, "var", f"Public variant {'+' if d > 0 else '−'}{abs(d)} bp: {IUPAC.get(text.upper(), text)}"
                            + (f", MAF {_fmt(v.get('maf'))}" if v and v.get("maf") is not None else "")))

    side(left, lambda i: i - len(left))
    out.append((f"[{allele}]", "snp", "the SNP"))
    side(right, lambda i: i + 1)
    return out


def mini_window(pos):
    """The card's mini locus browser window, BED coordinates: the SNP +- MINI_FLANK."""
    return max(0, pos - 1 - MINI_FLANK), pos + MINI_FLANK


def sv_window(pos, end):
    """An SV's window, BED coordinates: its span and a tenth of it either side, at least MINI_FLANK."""
    pad = max(MINI_FLANK, (end - pos + 1) // 10)
    return max(0, pos - 1 - pad), end + pad


def details(snp):
    """[(label, value)] for the card's closed Details: the transcript, the public sites (504-fish panel, Synchrosmolt
    parents, Axiom array), genetic map, flank variants and the reference base."""
    out = []
    if results.is_sv(snp):
        out.append(("Structural variant", ", ".join(x for x in (snp.get("svtype"), f"{snp['chrom']}:{snp['pos']:,}-{snp['end']:,}",
                                                                 f"{snp['length']:,} bp") if x)
                    + (f"; length in your file {snp['svlen']:,} bp" if snp.get("svlen") else "")))
        if snp.get("genes"):
            out.append((f"Genes it overlaps ({snp.get('n_genes')})", snp["genes"]))
        if snp.get("region_classes"):
            out.append(("Gene regions it overlaps", ", ".join(results.CLASS_LABELS.get(c, c) for c in snp["region_classes"].split(","))))
        if "peaks" in snp:
            out.append(("Robust ATAC peaks it overlaps", snp["peaks"]))
        if snp.get("regbuild_type"):
            out.append(("Ensembl regulatory features", snp["regbuild_type"].replace("_", " ")))
        if snp.get("gerp_score") is not None:
            out.append(("GERP constrained elements", f"overlapped; highest score {_fmt(snp['gerp_score'])}"))
    if snp.get("coding_consequence"):
        out.append(("Transcript", ", ".join(x for x in (snp.get("coding_transcript"),  # the consequence is in the tier line
                                                         snp.get("coding_codons") and f"codons {snp['coding_codons']}") if x)))
    if "public_af" in snp:
        out.append(("Public variant (504-fish panel)", public_af_text(snp) if snp.get("public_af") else
                    "a different variant at this position" if snp.get("public_af_alleles") == "other" else "not a site of the 504-fish panel"))
        if snp.get("public_af_aquafaang12_af") is not None:
            out.append(("AQUA-FAANG 12 fish", f"alt AF {_fmt(snp['public_af_aquafaang12_af'])}, imputation DR2 "
                        f"{_fmt(snp.get('public_af_aquafaang12_dr2'))}"))
    if "motif" in snp:
        out.append(("TF motifs (JASPAR 2024)", f"{snp['motif_tfs']} (largest change {_fmt(snp.get('motif_delta'))} bits)"
                    if snp.get("motif_changed") else "no motif change" if snp.get("motif")
                    else "not checked (outside a robust ATAC peak)" if not snp.get("chromatin") else "not checked"))
    if "synchrosmolt_af" in snp:
        out.append(("Synchrosmolt parents", f"MAF {_fmt(snp.get('synchrosmolt_af_maf'))}, alt AF "
                    f"{_fmt(snp.get('synchrosmolt_af_af'))} ({snp.get('synchrosmolt_af_ns')} fish)" if snp.get("synchrosmolt_af") else
                    "a different variant at this position" if snp.get("synchrosmolt_af_alleles") == "other" else "not a site"))
    if "axiom" in snp:
        out.append(("Axiom array (CGD study)", f"{snp.get('axiom_probe')}, MAF {_fmt(snp.get('axiom_maf'))} in {snp.get('axiom_ns')} fish"
                    if snp.get("axiom") else "a different variant at this position" if snp.get("axiom_alleles") == "other"
                    else "not on the array"))
    if "cm" in snp:
        out.append(("Genetic map (Brekke 2023)", f"{_fmt(snp.get('cm_female'))} cM female, {_fmt(snp.get('cm_male'))} cM male"
                    if snp.get("cm") else "outside the map's first and last marker on this chromosome"))
    if "flank_variants" in snp:
        out.append(("Variants within 35 bp", snp["flank_variants"]))
    if "ref_check" in snp:
        out.append(("Reference base", f"{snp.get('genome_base') or '?'} ({snp['ref_check']})"))
    return out


def gene_context(snp):
    """Nearest gene: label (ortholog fallback), ids, where the SNP is relative to it, orthologs and description."""
    where = "inside the gene" + (f", {snp['region_class'].replace('_', ' ')}" if snp.get("region_class") else "")
    sv = results.is_sv(snp)
    if sv:
        where = "the SV overlaps it" + (f" and {snp['n_genes'] - 1} other gene{'s' * (snp['n_genes'] > 2)}" if (snp.get("n_genes") or 0) > 1 else "")
    path = jobs.release() / "gene.parquet"
    if snp.get("gene_distance") and path.exists():
        hit = jobs.connect([jobs.release()]).execute(f"SELECT start, \"end\", strand FROM read_parquet('{path}') WHERE id = ?",
                                                     [snp["gene_id"]]).fetchone()
        if hit:
            start, end, strand = hit
            upstream = snp["pos"] <= start if strand == "+" else snp["pos"] > end
            where = f"{locus_svg.fmt_bp(snp['gene_distance'])} {'upstream of the TSS' if upstream else 'downstream of the gene end'}"
    name = snp.get("gene_name") or explore.aliases().get(snp["gene_id"])  # the catalogue's name when Ensembl has none
    return {"id": snp["gene_id"], "label": sl.gene_label(name, snp.get("gene_ortholog_human"), snp.get("gene_ortholog_zebrafish"),
                                                         snp["gene_id"]),
            "named": bool(name), "tip": "" if name else explore.UNNAMED_TIP,
            "biotype": snp.get("gene_biotype"), "strand": snp.get("gene_strand"),
            "description": re.sub(r"\s*\[Source:[^\]]*\]", "", snp.get("gene_description") or ""), "human": snp.get("gene_ortholog_human"),
            "zebrafish": snp.get("gene_ortholog_zebrafish"), "where": where, "url": reverse("snpportal:gene", args=[snp["gene_id"]]),
            "heading": ("Gene it overlaps most" if (snp.get("n_genes") or 0) > 1 else "Gene") if sv and not snp.get("gene_distance") else "Nearest gene",
            "salmobase": explore.SALMOBASE_GENE.format(snp["gene_id"])}


def known(snp):
    """The known association, said once: the nearest catalogue SNP (annotate's known_locus; at its position the effect
    allele is matched to the SNP's alleles), its evidence kind, effect, caveat, rs ID and DOIs, and every other
    catalogue row within the catalogue window."""
    rows = explore.nearby(snp["chrom"], snp["pos"], end=snp.get("end") if results.is_sv(snp) else None)
    row = next((r for r in rows if r.get("id") == snp["known_locus"]), {})
    kind = (row.get("badges") or [("", "", "")])[0]
    effect, allele, note = (row.get("effect") or "").rstrip("."), snp.get("known_effect_allele"), snp.get("known_effect_note")
    if allele and note:  # 'T (Met54) = early maturation (1SW)' -> 'effect allele T (alt) = early maturation (1SW)'
        effect = (f"effect allele {allele} ({note}) = {effect.split(' = ', 1)[1]}" if effect.startswith(allele + " ") and " = " in effect
                  else f"effect allele {allele} ({note})" + (f"; {effect}" if effect else ""))
    dist = snp.get("known_locus_dist")
    return {"id": snp["known_locus"], "trait": (row.get("trait") or "").replace("_", " "),
            "where": f"{locus_svg.fmt_bp(dist)} away" if dist else "inside this SV" if results.is_sv(snp) else "at this position",
            "kind": kind[1][:1].upper() + kind[1][1:],
            "kind_tip": kind[2], "effect": effect, "rsid": row.get("rsid"), "dois": row.get("dois", []),
            "flags": [b for b in row.get("badges", []) if b[0] == "caveat"], "caveat": row.get("caveat"),
            "others": [{"id": r["id"], "url": reverse("snpportal:variant", args=[f"{r['chrom']}-{r['pos']}"]) if (r.get("pos") or "").isdecimal()
                        else search.locus_url(r["chrom"], int(r["start"]), int(r["end"])),
                        "dist": locus_svg.fmt_bp(r["dist"]) if r["dist"] else "inside"} for r in rows if r.get("id") != snp["known_locus"]]}


def molqtl(snp):
    """molQTL section of the card (lead SNPs only): {features: [{tissue, kind, feature, url, bf, pi}], citation, licence}."""
    features = []
    for part in (snp.get("molqtl_features") or "").split("; "):
        m = MOLQTL.match(part.strip())
        if not m:
            continue
        tissue, kind, feature, bf, pi = m.groups()
        url = reverse("snpportal:gene", args=[feature]) if re.fullmatch(r"ENS[A-Z]{3}G\d+", feature) else None
        if re.fullmatch(r"\w+:\d+-\d+", feature):  # a peak in BED coordinates: show it 1-based, link it +- 2 kb
            chrom, span = feature.split(":", 1)
            a, b = span.split("-")
            feature = f"{chrom}:{int(a) + 1:,}-{int(b):,}"
            url = reverse("snpportal:locus") + "?" + urlencode({"r": f"{chrom}:{max(1, int(a) + 1 - 2000)}-{int(b) + 2000}"})
        features.append({"tissue": tissue, "kind": MOLQTL_KINDS.get(kind, kind), "feature": feature, "url": url, "bf": bf, "pi": pi})
    layer = explore.layer("molqtl")
    return {"features": features, "alleles": snp.get("molqtl_alleles"), "citation": layer.get("citation"),
            "licence": layer.get("licence"), "max_bf": layer.get("max_bf")}


def public_af_text(snp):
    """'MAF 0.48, alt AF 0.48 (484 of 1,008 alleles, 504 fish)' from the public_af columns."""
    ac, an, ns = snp.get("public_af_ac"), snp.get("public_af_an"), snp.get("public_af_ns")
    counts = f" ({ac:,} of {an:,} alleles, {ns:,} fish)" if isinstance(ac, int) and isinstance(an, int) and isinstance(ns, int) else ""
    return (f"MAF {_fmt(snp.get('public_af_maf'))}, alt AF {_fmt(snp.get('public_af_af'))}{counts}"
            + (f", alleles {snp['public_af_alleles'].replace('_', ' ')}" if snp.get("public_af_alleles") else ""))


def _fmt(v):
    return "n/a" if v is None else f"{v:.3g}" if isinstance(v, float) else str(v)


def card_context(request, ev, locus_url):
    return {"nav": "score", "title": ev["title"], "ev": ev, "hx": bool(request.headers.get("HX-Request")), "locus_url": locus_url}


def job_card(request, key, row, job):
    """Card context for one SNP of a job, for the request's trait (the Table's drawer shows it); a GWAS job's card adds
    the SNP's p, beta and fine-mapping (association.snp_line), and every card whether this browser's Design panel
    holds the SNP. None when the row doesn't exist."""
    from . import association, panel, predict
    con, types, where, chosen = results.open_result(request, key)
    hit = con.execute(results.CARD_SQL, [row]).fetchone()
    if hit is None:
        return None
    d = jobs.folder(key)
    synthetic = bool(job.get("synthetic_input") or job.get("synthetic_layers"))
    snp = dict(zip(types, hit))
    gwas_query = association.query_of(request)  # a GWAS job's fine-mapping settings
    sv = results.is_sv(types)
    start, end = sv_window(snp["pos"], snp["end"]) if sv else mini_window(snp["pos"])
    snps = user_snps(request, {"key": str(key), "chrom": snp["chrom"], "start": start, "end": end, "trait": chosen["trait"], "gwas": gwas_query})
    near = f"chrom = {lit(snp['chrom'])} AND " + (f'pos <= {end} AND "end" > {start}' if sv else f"pos > {start} AND pos <= {end}")
    selected = {i for i, in con.execute(f"SELECT file_row_number FROM v {where} {'AND' if where else 'WHERE'} {near}").fetchall()}
    for p in snps:
        p["out"] = p["row"] not in selected  # filtered out or taken out (−): hollow in the mini browser
    ev = evidence(snp, jobs.weights(d), chosen["trait"], synthetic, snps)
    ev["facts"] = ordered(ev["facts"] + gwas_chips(association.snp_line(request, key, row, job)))
    ctx = card_context(request, ev, f"{reverse('snpportal:locus')}?{urlencode({'key': key, 'row': row, **gwas_query})}")
    ctx.update(job=job, synthetic=synthetic, panel=panel.holds(request, snp), predict=predict.job_buttons(snp, key, row))
    return ctx


@private
def card(request, key, row):
    """A job's SNP: its card is the Table's evidence drawer (?snp=), where this link leads; an htmx request gets the
    card itself."""
    job = finished(key)
    if not request.headers.get("HX-Request"):
        params = {k: v for k, v in request.GET.items() if k not in ("tab", "snp")}
        return redirect(f"{reverse('snpportal:results', args=[key])}?{urlencode({'tab': 'table', **params, 'snp': row})}")
    ctx = job_card(request, key, row, job)
    if ctx is None:
        raise Http404("No such SNP")
    return render(request, "snpportal/card.html", ctx)


@private
def variant(request, spec):
    """/snp/variant/<chrom>-<pos>[-<ref>-<alt>]/: the evidence for one position, annotated on the fly (no job)."""
    m = VARIANT.match(spec)
    if not m:
        raise Http404("Write the variant as chrom-pos or chrom-pos-ref-alt, e.g. 25-28996360-C-T")
    try:
        chrom = sl.resolve_chrom(jobs.release(), m.group(1))
    except ValueError as e:
        raise Http404(str(e)) from None
    pos, ref, alt = int(m.group(2)), (m.group(3) or "").upper() or None, (m.group(4) or "").upper() or None
    trait = "all"  # tiers always count all 27 conditions
    try:
        snp = sl.annotate_position(jobs.release(), chrom, pos, ref, alt, trait, work_dir=jobs.results_dir())
    except snpscore.InputError as e:
        raise Http404(str(e)) from None
    snp["id"] = snp.get("id") or next((r["id"] for r in sl.catalog(jobs.release()) if r.get("chrom") == chrom and r.get("pos") == str(pos)), None)
    info = jobs.release_info()
    ev = evidence(snp, jobs.weights(), trait, bool(info.get("synthetic")))
    ctx = card_context(request, ev, f"{reverse('snpportal:locus')}?{urlencode({'r': region_text(chrom, max(0, pos - 1 - 10_000), pos + 10_000)})}")
    from . import predict
    ctx.update(nav="explore", title=ev["title"], synthetic=ev["synthetic"], crumbs=[("Locus browser", reverse("snpportal:locus")), ("Variant", None)],
               predict=predict.variant_buttons(snp, spec))
    return render(request, "snpportal/card.html" if ctx["hx"] else "snpportal/variant.html", ctx)
