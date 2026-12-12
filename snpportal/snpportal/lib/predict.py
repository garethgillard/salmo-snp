"""A sequence model's prediction for one SNP, on demand (G, 2026-11-25: a button on the SNP card): the released
ChromBPNet models of salmo-chrombpnet, run where the portal runs, as the models' own scorer runs them.

Needs numpy and onnxruntime, which the base install does not have (INSTALL below); both are imported only when a
prediction is asked for. A model's files are fetched once from where models.yaml says they are published, each
checked against the release's SHA256SUMS. The SNP itself goes nowhere.

The rules are the model release's (its scorer/chrombpnet_predict.py, which follows variant-scorer): a window of the
model's input length centred on the SNP, once with each allele and each also on the other strand; counts =
exp(log counts), the two strands averaged, and the profile logits likewise (the other strand's reversed); effect =
log2(alt counts / ref counts); jsd = the Jensen-Shannon distance of the two predicted profiles; the more accessible
allele's quantile among the model's predictions over its own training peaks; the percentile of |effect| and of jsd
among the model's 100,000 random public SNPs. The card uses all five fold models and their mean, as variant-scorer's
variant_summary_across_folds.py takes it (G, 2026-11-29: salmo-snp DECISIONS #82); with folds='heldout' only the fold
that held the SNP's chromosome out of training, as the release's benchmark and its test SNPs. When the release
publishes them, the empirical p-values against its shuffled null (scorer/null.npz, DECISIONS #80) and the percentiles
of the mean (scorer/background_mean.npz). self_test() compares this module with the release's own test SNPs."""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import threading
import time
import urllib.request
from pathlib import Path
from urllib.parse import urlsplit

import yaml

from snpscore import bbi

MODELS = Path(__file__).with_name("models.yaml")
PACKAGES = ("numpy", "onnxruntime")
# how to add them: a pip install, or one made with uv (README step 2: the line again, with the extra)
INSTALL = "pip install numpy onnxruntime (an install made with uv: its install line again, with salmo-snp[chrombpnet])"
BASES = "ACGT"
COMPLEMENT = str.maketrans(BASES, BASES[::-1])
_LOCK = threading.Lock()  # one download or prediction at a time in a process: each takes the cores it is given
WAIT = 120  # seconds a prediction waits for the ones before it (all five folds of a model: some seconds), then says busy
REFRESH = 24 * 3600  # seconds between checks of a model release's SHA256SUMS for files added or changed (refresh)


class Unavailable(Exception):
    """This install cannot run the model now (packages or model files are missing): the message says which."""


class NotScored(Exception):
    """The model has no prediction for this variant: the message says why."""


class NotPublished(Unavailable):
    """The model is trained, but its scorer (scorer/manifest.json and the files it names) is not published yet: it
    is listed in models.yaml ahead of them (G, 2026-11-30: the ImmunoMap's models), and works once they are there."""


def models(assembly):
    """The models published for an assembly, as models.yaml lists them ([] for an assembly without any)."""
    return list((yaml.safe_load(MODELS.read_text(encoding="utf-8")) or {}).get(assembly) or [])


def missing_packages():
    """The packages a prediction needs that this install lacks ([] when it can predict)."""
    return [p for p in PACKAGES if importlib.util.find_spec(p) is None]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url, target):
    request = urllib.request.Request(url, headers={"User-Agent": "salmo-snp"})
    with urllib.request.urlopen(request, timeout=60) as r, open(target, "wb") as out:
        while chunk := r.read(1 << 20):
            out.write(chunk)


def listed(sums):
    """{file: sha256} of a model release's SHA256SUMS."""
    return {line.split()[1].removeprefix("./"): line.split()[0] for line in sums.read_text().splitlines() if len(line.split()) == 2}


def unlisted(name, want):
    """Raise when the model's release does not list `name`: NotPublished for a scorer not published yet."""
    if name not in want:
        if name == "scorer/manifest.json":
            raise NotPublished("not published yet")
        raise Unavailable(f"{name} is not among the model's published files")


def refresh(base, folder):
    """A model release can change in place: files added and files replaced (2026-12-01: the shuffled null with a new
    scorer/manifest.json). When the SHA256SUMS fetched with the files is older than REFRESH, fetch it again and remove
    the files whose checksum it no longer lists, so that they are fetched again when next used. Without a network the
    files kept are used, and it tries again an hour later."""
    sums = Path(folder) / "SHA256SUMS"
    try:
        if not sums.exists() or time.time() - sums.stat().st_mtime < REFRESH:
            return
        part = sums.with_name("SHA256SUMS.part")
        download(base + "SHA256SUMS", part)
    except OSError:
        os.utime(sums, (time.time(), time.time() - REFRESH + 3600))
        return
    old, new = listed(sums), listed(part)
    for name, digest in old.items():
        if new.get(name) != digest:
            (Path(folder) / name).unlink(missing_ok=True)
    part.rename(sums)


def fetch(model, folder, name):
    """The model's file `name` (as in its release: scorer/fold_2.onnx) under `folder`, fetched on first use from the
    model's `url` and checked against the release's SHA256SUMS. On the server that publishes the model
    (SNPSCORE_SALMOBASE: snpscore.bbi.local) it is the published file itself, where it is."""
    base = model["url"].rstrip("/") + "/"
    served = bbi.local(base + name)
    if "://" not in served:
        return Path(served)
    here = bbi.local(base + "SHA256SUMS")
    if "://" not in here:  # on the server that publishes the model: its own list says what is published, no request
        unlisted(name, listed(Path(here)))
    folder = Path(folder)
    target = folder / name
    if name == "scorer/manifest.json":  # once a day, whether the release changed since its files were fetched
        refresh(base, folder)
    if target.exists():
        return target
    if not base.startswith("https://"):
        raise Unavailable(f"The model's address is not https: {base}")
    try:
        folder.mkdir(parents=True, exist_ok=True)
        sums = folder / "SHA256SUMS"
        want = listed(sums) if sums.exists() else {}
        if name not in want:  # not read yet, or published since this install read the list (a scorer added later)
            download(base + "SHA256SUMS", sums.with_name("SHA256SUMS.part"))
            sums.with_name("SHA256SUMS.part").rename(sums)
            want = listed(sums)
        unlisted(name, want)
        target.parent.mkdir(parents=True, exist_ok=True)
        part = target.with_name(target.name + ".part")
        download(base + name, part)
        if sha256(part) != want[name]:
            part.unlink()
            raise Unavailable(f"{name} did not match the model's checksum after its download: try again")
        part.rename(target)
    except OSError as e:  # no network, no room, the address gone
        raise Unavailable(f"The model's files could not be fetched from {urlsplit(base).hostname}: {e}") from None
    return target


def one_hot(np, seqs):
    """(n, length, 4) float32, columns A, C, G, T; any other letter (N) is all zeros, as in variant-scorer."""
    table = np.zeros((256, 4), dtype=np.float32)
    for i, b in enumerate(BASES):
        table[ord(b), i] = table[ord(b.lower()), i] = 1
    return table[np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8)].reshape(len(seqs), -1, 4)


def softmax(np, x):
    """variant-scorer's softmax of one row of logits: centred on the mean."""
    e = np.exp(x - x.mean())
    return e / e.sum()


def js_distance(np, p, q):
    """scipy.spatial.distance.jensenshannon(p, q, base=2) of two profiles."""
    p, q = p / p.sum(), q / q.sum()
    m = (p + q) / 2
    with np.errstate(divide="ignore", invalid="ignore"):
        left = np.where(p > 0, p * np.log(p / m), 0.0).sum()
        right = np.where(q > 0, q * np.log(q / m), 0.0).sum()
    return float(np.sqrt(max((left + right) / np.log(2) / 2, 0)))


def onnx_runner(path, output_length, threads=1):
    """A function from one-hot sequences (n, input length, 4) to (profile logits (n, output length), log counts (n,))
    of one fold model."""
    import onnxruntime as ort
    options = ort.SessionOptions()
    options.intra_op_num_threads, options.inter_op_num_threads = int(threads), 1
    session = ort.InferenceSession(str(path), options, providers=["CPUExecutionProvider"])
    name = session.get_inputs()[0].name
    widths = [o.shape[-1] for o in session.get_outputs()]
    profile, count = widths.index(output_length), widths.index(1)

    def run(x):
        out = session.run(None, {name: x})
        return out[profile], out[count][:, 0]
    return run


def oriented(base, ref, alt):
    """(ref, alt, on the other strand) as the genome has them: one of the two alleles must be the genome's base at the
    SNP, read on its strand or on the other one."""
    if base in (ref, alt):
        return ref, alt, False
    other = ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
    if base in other:
        return *other, True
    raise NotScored(f"Neither allele ({ref}, {alt}) is the genome's base here ({base or 'none'}): another assembly's position?")


def pvalue(null, value):
    """variant-scorer's right-tail empirical p-value (get_pvals, tail='right'): (the number of null scores at least
    `value` + 1) / (the null's size + 1); `null` sorted."""
    import numpy as np
    return float((len(null) - np.searchsorted(null, value, side="left") + 1) / (len(null) + 1))


def predict(model, folder, sequence, chrom, pos, ref, alt, threads=1, runners=None, folds="heldout"):
    """The model's prediction for one SNP: a dict of what was scored (chrom, pos, ref, alt as on the genome's strand,
    `other_strand` when the input's alleles were read on the other one), the fold model (or 'all'), ref_counts and
    alt_counts (predicted Tn5 cuts in the output window around the SNP), effect (log2 alt/ref), score (|effect|),
    percentile, jsd, jsd_percentile, active_allele_quantile, and ref_profile and alt_profile (predicted cuts per base
    over the output window, the SNP at its middle). `folds`: 'heldout', the fold model that held the SNP's chromosome
    out; or 'all', every fold model and their mean as variant-scorer's summary across folds (each score, the counts and
    the profiles averaged; score = the mean of |effect|), with fold_effects (each fold's effect), heldout_fold,
    heldout_effect and heldout_percentile. pvalue and jsd_pvalue: the empirical p-values of score and jsd against the
    release's shuffled null (the fold's, or the geometric mean of the folds'), None without one; a percentile of the
    mean needs the release's background_mean (else None). `sequence(chrom, start, end)` gives the genome's bases (BED
    coordinates); `folder` holds the model's files (fetch); `runners` ({fold: run}) keeps fold models between calls,
    and tests give their own. Raises Unavailable (packages or files) or NotScored (this variant)."""
    ref, alt = str(ref or "").upper(), str(alt or "").upper()
    if len(ref) != 1 or len(alt) != 1 or ref not in BASES or alt not in BASES or ref == alt:
        raise NotScored("Only single-base changes (A, C, G, T) are predicted")
    absent = missing_packages() if runners is None else [p for p in missing_packages() if p == "numpy"]
    if absent:
        raise Unavailable(f"This install lacks {' and '.join(absent)}, which the model needs: {INSTALL}")
    import numpy as np
    if not _LOCK.acquire(timeout=WAIT):
        raise Unavailable("The model is busy with other predictions: try again in a moment")
    try:
        m = json.loads(fetch(model, folder, "scorer/manifest.json").read_text())
        length, out_length = int(m["input_length"]), int(m["output_length"])
        flank, sizes = length // 2, m["chrom_sizes"]
        chrom = str(chrom)
        if chrom not in sizes:
            raise NotScored(f"The model covers chromosomes {next(iter(sizes))}-{list(sizes)[-1]} of {m.get('assembly', 'its assembly')}")
        if not (pos - flank > 0 and pos + flank <= int(sizes[chrom])):
            raise NotScored(f"Too close to the chromosome's end: the model's {length:,}-bp window does not fit")
        window = sequence(chrom, pos - 1 - flank, pos - 1 + flank).upper()
        if len(window) != length:
            raise Unavailable("The genome sequence around the SNP could not be read")
        ref, alt, other = oriented(window[flank], ref, alt)
        heldout = next(int(k) for k, f in m["folds"].items() if chrom in f["test"])
        use = sorted(int(k) for k in m["folds"]) if folds == "all" else [heldout]
        both = one_hot(np, [window[:flank] + ref + window[flank + 1:], window[:flank] + alt + window[flank + 1:]])
        x = np.ascontiguousarray(np.concatenate([both, both[:, ::-1, ::-1]]))
        with np.load(fetch(model, folder, m["peak_counts"]["file"])) as z:
            peaks = {k: np.sort(z[f"fold_{k}"].astype(np.float64)) for k in use}
        per = {}
        for k in use:  # one fold model at a time: each holds about 150 MB while it runs
            run = (runners or {}).get(k)
            if run is None:
                run = onnx_runner(fetch(model, folder, m["folds"][str(k)]["onnx"]), out_length, threads)
                if runners is not None:
                    runners[k] = run
            logits, logcounts = run(x)
            counts = np.exp(logcounts.astype(np.float32)).astype(np.float64)
            rc, ac = (counts[0] + counts[2]) / 2, (counts[1] + counts[3]) / 2
            rp = softmax(np, ((logits[0] + logits[2, ::-1]) / 2).astype(np.float64))
            ap = softmax(np, ((logits[1] + logits[3, ::-1]) / 2).astype(np.float64))
            quantile = lambda c, k=k: max(float(np.searchsorted(peaks[k], c, side="left")) / len(peaks[k]), 1 / len(peaks[k]))
            per[k] = {"ref_counts": float(rc), "alt_counts": float(ac), "effect": float(np.log2(ac / rc)), "jsd": js_distance(np, ap, rp),
                      "active_allele_quantile": max(quantile(rc), quantile(ac)), "ref_profile": rp * rc, "alt_profile": ap * ac}
        with np.load(fetch(model, folder, m["background"]["file"])) as z:
            background = {key: np.sort(z[key].astype(np.float64)) for key in ("abs_logfc", "jsd")}
        mean_bg = null = None
        if folds == "all" and m.get("background_mean"):
            with np.load(fetch(model, folder, m["background_mean"]["file"])) as z:
                mean_bg = {key: np.sort(z[key].astype(np.float64)) for key in ("abs_logfc", "jsd")}
        if m.get("null"):  # 1,000,000 scores a fold, published sorted (checked: a sort only when they are not)
            with np.load(fetch(model, folder, m["null"]["file"])) as z:
                null = {(k, key): z[f"fold_{k}_{key}"] for k in use for key in ("abs_logfc", "jsd")}
            null = {key: a if bool(np.all(a[:-1] <= a[1:])) else np.sort(a) for key, a in null.items()}
    finally:
        _LOCK.release()
    share = lambda values, v: float(np.searchsorted(values, v, side="left")) / len(values)
    mean = lambda key: float(np.mean([per[k][key] for k in use]))
    score = float(np.mean([abs(per[k]["effect"]) for k in use]))
    pvalues = lambda key, value: (float(np.exp(np.mean([np.log(pvalue(null[(k, key)], value(k))) for k in use])))
                                  if null else None)  # the folds' geometric mean, as variant_summary_across_folds.py
    out = {"model": m["model"], "version": m["version"], "fold": "all" if folds == "all" else heldout, "chrom": chrom,
           "pos": int(pos), "ref": ref, "alt": alt, "other_strand": other, "ref_counts": mean("ref_counts"),
           "alt_counts": mean("alt_counts"), "effect": mean("effect"), "score": score, "jsd": mean("jsd"),
           "active_allele_quantile": mean("active_allele_quantile"),
           "pvalue": pvalues("abs_logfc", lambda k: abs(per[k]["effect"])), "jsd_pvalue": pvalues("jsd", lambda k: per[k]["jsd"]),
           "ref_profile": [round(float(v), 5) for v in np.mean([per[k]["ref_profile"] for k in use], axis=0)],
           "alt_profile": [round(float(v), 5) for v in np.mean([per[k]["alt_profile"] for k in use], axis=0)]}
    if folds == "all":
        out.update(fold_effects=[per[k]["effect"] for k in use], heldout_fold=heldout, heldout_effect=per[heldout]["effect"],
                   heldout_percentile=share(background["abs_logfc"], abs(per[heldout]["effect"])),
                   percentile=share(mean_bg["abs_logfc"], score) if mean_bg else None,
                   jsd_percentile=share(mean_bg["jsd"], out["jsd"]) if mean_bg else None)
    else:
        out.update(percentile=share(background["abs_logfc"], score), jsd_percentile=share(background["jsd"], out["jsd"]))
    return out


def self_test(model, folder, sequence, limit=None, threads=1):
    """This module against the model release's own test SNPs (scorer/test_variants.tsv: variant-scorer's scores of 200
    SNPs, each by its held-out fold): (SNPs compared, the largest difference of effect, jsd, active-allele quantile and,
    once the release has its null, of the p-values of |effect| and jsd: 0 before). The release's own scorer accepts
    0.001; its p-values lie within about 1.4e-4 of variant-scorer's (the null's float32 ties)."""
    fetch(model, folder, "scorer/manifest.json")  # NotPublished for a model whose scorer is not published yet
    lines = fetch(model, folder, "scorer/test_variants.tsv").read_text().splitlines()
    head, runners, worst, n = lines[0].split("\t"), {}, [0.0, 0.0, 0.0, 0.0], 0
    pairs = (("effect", "logfc"), ("jsd", "jsd"), ("active_allele_quantile", "active_allele_quantile"))
    for line in lines[1:][:limit]:
        r = dict(zip(head, line.split("\t")))
        got = predict(model, folder, sequence, r["chrom"], int(r["pos"]), r["ref"], r["alt"], threads, runners)
        worst[:3] = [max(w, abs(got[a] - float(r[b]))) for w, (a, b) in zip(worst, pairs)]
        if got["pvalue"] is not None and r.get("abs_logfc_pval"):
            worst[3] = max(worst[3], abs(got["pvalue"] - float(r["abs_logfc_pval"])), abs(got["jsd_pvalue"] - float(r["jsd_pval"])))
        n += 1
    return n, *worst
