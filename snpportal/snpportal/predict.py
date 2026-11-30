"""Predictions on demand (G, 2026-11-25: "see the effect with a button in the snp card ... on demand from the
server"): the SNP card's button runs a sequence model for that one SNP where the portal runs, and shows what the
model predicts for each allele. The models are lib/models.yaml's (the gill ChromBPNet model first) and lib/predict.py
runs them; this module is the card's button, the two addresses behind it and the result.

A job's SNP is named by its job and row, so its position is in no address; a variant page's is public already.
Nothing is stored: the last results stay in this process's memory, so a second click costs nothing. Without the
packages the model needs (numpy and onnxruntime, not in the base install) the card says how to get them."""
from __future__ import annotations

import os
from collections import OrderedDict
from pathlib import Path

from django.http import Http404
from django.shortcuts import render
from django.urls import reverse
from django.utils.safestring import mark_safe

from . import figures, jobs, palette, results
from .lib import predict as lp
from .views import private

CACHE_SIZE = 256
SIGNIFICANT = 0.01  # the p-value a prediction is marked under (G, 2026-11-29: DECISIONS #81, the paper's cut-off)
FOLD_SCALE = 0.1  # the fold strips' least half-width in log2 (about 7%): no change looks small however the folds scatter
_CACHE = OrderedDict()  # (model, version, chrom, pos, ref, alt) -> lib.predict.predict's result


def models_dir():
    """Where the models' files are kept once fetched: SNPPORTAL_MODELS_DIR, else models/ beside the results folder
    (the data folder of a local install)."""
    return Path(jobs.setting("SNPPORTAL_MODELS_DIR", "") or jobs.results_dir().parent / "models")


def buttons(snp, url):
    """The card's one button for a single-base SNP of an assembly with models, which runs them all (G, 2026-11-26:
    "give the result for gill and liver when the button is pressed"): [{name: 'all', label, what, url, missing}], else
    []. `url(name)` gives the address of the predictions; `missing` says how to get the packages when this install
    lacks them (then there is no button)."""
    ref, alt = str(snp.get("ref") or ""), str(snp.get("alt") or "")
    found = lp.models(jobs.manifest().get("assembly", ""))
    if results.is_sv(snp) or len(ref) != 1 or len(alt) != 1 or not found:
        return []
    absent = lp.missing_packages()
    missing = f"needs {' and '.join(absent)} in this install: {lp.INSTALL}" if absent else ""
    family, tissues = label_parts(found)
    return [{"name": "all", "label": family, "what": tissues, "url": url("all"), "missing": missing}]


def label_parts(found):
    """('ChromBPNet', 'gill, liver, head kidney PBS'): the models' common name and what tells them apart (the first
    letter in lower case, so that PBS and Vibrio keep theirs)."""
    labels = [m["label"] for m in found]
    family = labels[0].split()[0] if all(x.split()[0] == labels[0].split()[0] for x in labels) else ""
    lower = lambda text: text[:1].lower() + text[1:]
    return family or "the sequence models", ", ".join(lower(x[len(family):].strip()) or x for x in labels)


def share(x):
    """A percentile (0 to 1) as a percentage for a sentence: one decimal, and never a rounded-up '100.0'."""
    return ">99.9" if x >= 0.9995 else f"{100 * x:.1f}"


def rank(x):
    """A percentile among random SNPs, in words: 'top 1%', or 'larger than 38.7%' for the lower half."""
    return f"top {max(1, round(100 * (1 - x)))}%" if x >= 0.5 else f"larger than {share(x)}%"


def percent(effect):
    """A log2 fold change as a signed change in percent: -0.093 -> '-6%'."""
    change = 100 * (2 ** effect - 1)
    return f"{change:+.0f}%" if abs(change) >= 1 else f"{change:+.1f}%"


def result(model, p, ref, alt, fold_scale=FOLD_SCALE):
    """What the result shows of one prediction `p` (lib.predict.predict) for the row's alleles ref>alt, the effect
    first (G, 2026-11-26: "make it obvious the size difference in the atac peak, not just p-value significance of
    it"): the five fold models' changes as dots with their mean as a line on `fold_scale` (G, 2026-11-29; in the place
    of the bars of each allele's signal, 2026-11-30), the change in percent, and in an (i) bubble its log2, the folds'
    range, each allele's predicted signal, its rank, the peak, the p-value against the model's shuffled null (when the
    release has one; P < 0.01 marked, DECISIONS #81) and the model's source; its profiles for the fold under the rows."""
    up = p["effect"] > 0
    words = model.get("direction") or ["higher", "lower"]
    colour = palette.EFFECTS["up" if up else "down"]
    change = 100 * (2 ** p["effect"] - 1)
    folds = p.get("fold_effects") or []
    by = f"the mean of the {len(folds)} fold models" if len(folds) > 1 else f"fold {p['fold']} model"
    title = f"{model['label']}: predicted signal with each allele at {p['chrom']}:{p['pos']:,}"
    desc = (f"{model['label']} {p['version']} ({by}): predicted signal per base with the ref allele {p['ref']} "
            f"and the alt allele {p['alt']}. A model's prediction, not a measurement.")
    detail = [f"log2 {results.score_number(p['effect'], sign=True)}"
              + (f", {by} ({results.score_number(min(folds), sign=True)} to {results.score_number(max(folds), sign=True)})"
                 if len(folds) > 1 else ""),
              f"predicted signal {p['ref_counts']:,.0f} with {p['ref']}, {p['alt_counts']:,.0f} with {p['alt']}"]
    if p.get("percentile") is not None:
        detail.append(f"{rank(p['percentile'])} of random SNPs")
    elif p.get("heldout_percentile") is not None:  # the mean has no percentiles until the release has them
        detail.append(f"the held-out fold's change: {rank(p['heldout_percentile'])} of random SNPs")
    detail.append(f"a peak like the model's top {max(1, round(100 * (1 - p['active_allele_quantile'])))}%"
                  if p["active_allele_quantile"] >= 0.05 else "little predicted signal here")  # the more accessible allele's
    pv = p.get("pvalue")
    if pv is not None:
        detail.append(f"p = {pv:.2g} against the model's shuffled null")
    if model.get("source"):
        detail.append(model["source"])
    return {"p": p, "up": up, "way": words[0 if up else 1] if p["effect"] else "the same", "arrow": "↑" if up else "↓" if p["effect"] else "",
            "change": f"{abs(change):.0f}%" if abs(change) >= 1 else f"{abs(change):.1f}%",  # the arrow and the words say which way
            "detail": "; ".join(detail), "significant": pv is not None and pv < SIGNIFICANT,
            "window": f"{len(p['ref_profile']):,}", "other_strand": f"{ref}>{alt}" if p["other_strand"] else "",
            "strip": mark_safe(figures.fold_strip(folds or [p["effect"]], p["effect"], colour, fold_scale,
                                                  f"{model['label']}, its {len(folds)} fold models: "
                                                  + ", ".join(percent(v) for v in folds) + f"; the line, their mean: {percent(p['effect'])}"
                                                  if len(folds) > 1 else f"{model['label']}: {percent(p['effect'])}")),
            "figure": mark_safe(figures.profiles(p["ref_profile"], p["alt_profile"], p["ref"], p["alt"], colour, title, desc))}


def run(model, chrom, pos, ref, alt):
    """One model's prediction for one SNP (lib.predict.predict), kept in this process's memory."""
    from . import locus  # imported here: locus imports this module for the card
    key = (model["name"], model.get("version"), str(chrom), int(pos), str(ref).upper(), str(alt).upper())
    p = _CACHE.get(key)
    if p is None:
        threads = max(1, min(4, os.cpu_count() or 1))  # 25 fold models a click: about 0.35 s each on 4 cores, 0.85 s on 1
        p = lp.predict(model, models_dir() / model["name"] / str(model.get("version", "")), locus.reference, chrom, int(pos),
                       ref, alt, threads, folds="all")  # every fold model, their mean (G, 2026-11-29: DECISIONS #82)
        _CACHE[key] = p
        while len(_CACHE) > CACHE_SIZE:
            _CACHE.popitem(last=False)
    _CACHE.move_to_end(key)
    return p


def fragment(request, name, chrom, pos, ref, alt):
    """The predictions of every model of the assembly (name 'all'), or of one, for one SNP: the HTML that replaces the
    card's button. A row per model, the fold strips on one scale under one axis so that the tissues compare (G,
    2026-11-30: ready for a model per condition once they are trained); the notes in an (i) above the rows, the
    profiles in a fold under them."""
    found = [m for m in lp.models(jobs.manifest().get("assembly", "")) if name in ("all", m["name"])]
    if not found:
        raise Http404("No such model for this assembly")
    done = []
    for model in found:
        try:
            done.append((model, run(model, chrom, pos, ref, alt), None))
        except (lp.NotScored, lp.Unavailable) as e:
            done.append((model, None, str(e)))
    fold_scale = max([FOLD_SCALE] + [abs(v) for _, p, _ in done if p for v in p.get("fold_effects") or [p["effect"]]])
    family, _ = label_parts(found)
    rows = [{"model": m, "short": m["label"][len(family):].strip() or m["label"], "problem": problem,
             **(result(m, p, ref, alt, fold_scale) if p else {})} for m, p, problem in done]
    return render(request, "snpportal/_predict.html", {
        "rows": rows, "family": family, "local": bool(jobs.setting("SNPPORTAL_LOCAL", False)),
        "p": next((p for _, p, _ in done if p), None), "axis": mark_safe(figures.fold_axis(fold_scale)),
        "profiles": any(r.get("figure") for r in rows),
        "methods": list(dict.fromkeys(m["method"] for m in found if m.get("method"))),
        "licences": list(dict.fromkeys(m["licence"] for m in found if m.get("licence")))})


@private
def job(request, key, row, name):
    """A job's SNP: the address names the job and the row, and the position is read here."""
    from . import locus
    locus.finished(key)
    con, types, _, _ = results.open_result(request, key)
    hit = con.execute(results.CARD_SQL, [row]).fetchone()
    if hit is None:
        raise Http404("No such SNP")
    snp = dict(zip(types, hit))
    if not buttons(snp, lambda n: ""):
        raise Http404("No model for this row")
    return fragment(request, name, snp["chrom"], snp["pos"], snp["ref"], snp["alt"])


@private
def variant(request, spec, name):
    """A variant page's SNP, /snp/variant/<chrom>-<pos>-<ref>-<alt>/predict/<model>/."""
    from . import locus
    from .lib import locus as sl
    m = locus.VARIANT.match(spec)
    if not m or not m.group(3) or not m.group(4):
        raise Http404("Write the variant as chrom-pos-ref-alt, e.g. 25-28996360-C-T")
    try:
        chrom = sl.resolve_chrom(jobs.release(), m.group(1))
    except ValueError as e:
        raise Http404(str(e)) from None
    return fragment(request, name, chrom, int(m.group(2)), m.group(3), m.group(4))


def job_buttons(snp, key, row):
    return buttons(snp, lambda name: reverse("snpportal:predict_job", args=[key, row, name]))


def variant_buttons(snp, spec):
    return buttons(snp, lambda name: reverse("snpportal:predict_variant", args=[spec, name]))
