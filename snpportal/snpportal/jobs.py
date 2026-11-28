"""Jobs: every upload or candidate list becomes a folder results/<uuid>/ that a small thread pool annotates.

A job folder (0700, files 0600) holds:
- job.json: state (queued/running/done/failed), stage, timings and provenance, always written atomically
- input.<ext>: the list to score, deleted as soon as annotation ends
- result.parquet from snpscore.annotate, and tiers.parquet with the tiers of every preset, so switching presets
  never rescores
- summary.json, and validation.json / rejects.tsv when snpscore writes them
- weights.yaml and manifest.json copied from the release, so editing the release never changes an existing job
- GWAS jobs (input_kind 'gwas'): sumstats.parquet, gwas.json (QC) and gwas.parquet (statistics with alleles turned to
  Ssal_v3.1, keyed by the result's file_row_number), read by association.py
- SV jobs (input_kind 'sv'): structural variants or any regions, annotated by snpscore.annotate_svs (each scored by what
  it overlaps); their pages say SVs where SNP pages say SNPs (sv_wording)

Log lines carry an event name, job_ref (a hash of the key), counts and timings: never SNPs or file names."""
from __future__ import annotations

import contextvars
import gc
import gzip
import hashlib
import inspect
import json
import math
import logging
import os
import re
import shutil
import tempfile
import threading
import time
import uuid
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path

import duckdb
import yaml
from django.conf import settings

import snpscore
from snpscore.annotate import user_message
from snpscore.formats import lit
from snpscore.pool import maf_bin_sql

from . import figures

log = logging.getLogger("snpportal")
STALE = 300  # seconds without a heartbeat before a queued or running job is given up (server restarted)
MAX_QUEUED = 10
TIER_COLUMNS = ("tier", "tier_score", "tier_evidence", "tier_terms")
PUBLIC_AF = "504-fish panel: mostly wild and farmed fish from Bertolotti et al. 2020 plus the 12 AQUA-FAANG fish"  # public_af (R1)

_lock = threading.RLock()
_queued, _running, _deleted = set(), set(), set()  # job keys; _deleted: 'Delete now' while running, removed when run() ends
_executor = None


class QueueFull(Exception):
    """Too many jobs are waiting; try again in a minute."""


class InputError(ValueError):
    """The input can't be scored; the message says why and how to fix it."""


class Deleted(Exception):
    """The job folder was deleted while the job ran."""


def setting(name, default):
    return getattr(settings, name, default)


_current = contextvars.ContextVar("snpportal_release", default=None)  # I17: the release of this request or job


def release():
    """The release folder a page or job reads: the job's own, the Design panel's own, or the one chosen on a local
    install (I17: set per request by `middleware`, per job by `run`), else settings.SNPSCORE_RELEASE."""
    return _current.get() or Path(settings.SNPSCORE_RELEASE).resolve()  # resolved: DuckDB's allowed_directories refuses symlinks


# ---- several releases (ROADMAP I17; local installs) ----

def installed():
    """{version: folder} of the releases this install holds: settings.SNPSCORE_RELEASE and every release under
    SNPPORTAL_RELEASES_DIR (salmo-snp's data folder releases/; on a server, the folder holding one release per species)."""
    base = Path(settings.SNPSCORE_RELEASE).resolve()
    out = {manifest(base).get("version") or base.name: base}
    where = setting("SNPPORTAL_RELEASES_DIR", None)
    if where:
        for m in sorted(Path(where).glob("*/manifest.json")):
            out.setdefault(manifest(m.parent).get("version") or m.parent.name, m.parent.resolve())
    return out


# ---- species (one release is for one species; the species bar picks which the pages read) ----

SALMON = {"key": "atlantic_salmon", "name": "Atlantic salmon", "latin": "Salmo salar", "prefix": "ssa",
          "example": {"region": "25:28985000-29010000", "label": "vgll3"}}  # releases from before manifest `species`
SPECIES_COOKIE = "snp_species"


def species(where=None):
    """The species of a release (default: the current one): {key, name, latin, prefix, example: {region, label}}."""
    own = manifest(where).get("species") or {}
    return {**SALMON, **own} if own.get("key", SALMON["key"]) == SALMON["key"] else {"prefix": "chr", **own}


def species_releases():
    """{species key: release folder} for the species bar: per species the default release (SNPSCORE_RELEASE) when it
    is that species', else the release this code names for it (serve.RELEASES) when that is installed, else the
    newest installed one (by build date, then version). So a server that reads the folder where releases are
    published shows the releases its version names, not one that was published since."""
    from .serve import RELEASES
    out, found = {}, installed()
    default = next(iter(found.values()))
    named = [found[v] for v in RELEASES.values() if v in found and found[v] != default]
    newest = sorted((f for f in found.values() if f != default and f not in named),
                    key=lambda f: (manifest(f).get("created") or "", f.name), reverse=True)
    for folder in [default, *named, *newest]:
        out.setdefault(species(folder)["key"], folder)
    return out


def species_choices():
    """[{key, name, latin, current}] for the species bar; [] when the install holds one species only."""
    here = species()["key"]
    found = species_releases()
    return [{**species(folder), "current": key == here} for key, folder in found.items()] if len(found) > 1 else []


def _choice():
    return results_dir().parent / "release-in-use.json"


def chosen():
    """The release the user picked on the Releases page (a local install with several), or None for the default."""
    if not local():
        return None
    return installed().get(read_json(_choice()).get("version"))


def choose(version):
    """Use release `version` (installed) for new work; None: back to the default."""
    if version is None:
        _choice().unlink(missing_ok=True)
    elif version in installed():
        _write_json(_choice(), {"version": version, "chosen_utc": utc()})


def release_for(version):
    """The installed folder of release `version`, or None (not installed)."""
    return installed().get(version) if version else None


JOB_URL = re.compile(r"/results/([0-9a-f-]{36})/")


def for_request(request):
    """The release a request reads (I17): a job's pages read the job's own release (job.json), the Design panel its
    own (panel.json), a saved project version its own (meta.json); other pages the release of the species chosen on
    the species bar (a cookie), which on a local install is the one picked on the Releases page when that is the same
    species'. None: the default."""
    if len(installed()) < 2:
        return None
    m = JOB_URL.search(request.path)
    if m:
        try:
            own = release_for(read_json(folder(m.group(1)) / "job.json").get("release"))
        except ValueError:
            own = None
        if own:
            return own
    if "/panel/" in request.path:
        from . import panel
        d = panel._folder(request)
        own = release_for(read_json(d / "panel.json").get("release")) if d else None
        if own:
            return own
    m = re.search(r"/projects/([^/]+)/(\d+)/", request.path)
    if m:
        try:
            from . import projects
            own = release_for(read_json(projects.root() / m.group(1) / f"v{int(m.group(2))}" / "meta.json").get("release"))
        except (OSError, ValueError):
            own = None
        if own:
            return own
    picked, wanted = chosen(), request.COOKIES.get(SPECIES_COOKIE)
    by_species = species_releases()
    if wanted in by_species and not (picked and species(picked)["key"] == wanted):
        return by_species[wanted]
    return picked


def wording(where=None):
    """[(pattern, replacement)] that turn the pages' Atlantic salmon wording into that of another species' release:
    the assembly and the older one, the number of chromatin conditions, the chromosome names, the species' names and
    the release's own pairs (layers.yaml species.wording, e.g. the samples and the public SNP set). The pages are
    written for salmon, the first species, and its 27 conditions; this is the one place that says what differs (for a
    salmon release only the number of conditions, when it has another, as 2026-11-05's 21)."""
    m, sp = manifest(where), species(where)
    chromatin = next((layer for layer in m.get("layers", []) if layer["name"] == "chromatin"), {})
    n = sum(1 for c in chromatin.get("columns", []) if c not in ("summary", "id"))
    count = [(re.compile(r"\b27(?=\s+(?:chromatin\s+|sample\s+|AQUA-FAANG\s+)?(?:conditions|tissues and stages))"), str(n))] \
        if n and n != len(CONDITIONS) else []  # the pages say 27 (salmon since 2026-11-20); 2026-11-05 has 21
    if sp["key"] == SALMON["key"]:
        return count
    older = (m.get("rsid") or {}).get("older") or "an older assembly"
    span = str(m.get("chromosomes", "")).split(" (")[0]
    latin, prefix = sp.get("latin", ""), sp.get("prefix", "chr")
    pairs = [(re.escape(a), b) for a, b in sp.get("wording") or []]
    pairs += [(r"Ssal_v3\.1", m.get("assembly", "")), (r"ICSASG_v2", older), (r"Salmo_salar", latin.replace(" ", "_")),
              (r"(?<!title=\")Salmo salar", latin), (r"(?<!>)Atlantic salmon", sp["name"].lower()), (r"\bssa(?=\d)", prefix), (r"\bSsa(?=\d+p|&lt;chromosome|<chromosome)", prefix.capitalize()),
              (r"(?<=[Cc]hromosomes )1[-–]29", span), (r"\b1[-–]29(?= \(Ensembl)", span)]
    return [(re.compile(a), b) for a, b in pairs] + count


def middleware(get_response):
    """settings.MIDDLEWARE 'snpportal.jobs.middleware': each request reads its own release (for_request), and a page
    of another species than salmon gets that release's wording (wording)."""
    def with_release(request):
        token = _current.set(for_request(request))
        cut = figures.use_cuts(job_cuts(request))
        try:
            response = get_response(request)
            kind = response.get("Content-Type", "")
            if not response.streaming and kind.startswith(("text/html", "image/svg")) and not request.path.endswith(("/releases/", "/about/scoring/")):
                pairs = wording() + sv_wording(request)
                if pairs:
                    text = response.content.decode(response.charset or "utf-8")
                    for pattern, replacement in pairs:
                        text = pattern.sub(lambda _m, r=replacement: r, text)
                    response.content = text.encode(response.charset or "utf-8")
            return response
        finally:
            figures._cuts.reset(cut)
            _current.reset(token)
    return with_release


def job_cuts(request):
    """The score cut-offs of the job whose page `request` is (its weights.yaml's tiers; also the Locus browser drawing a
    job's SNPs, ?key=), or of the Design panel or a saved project version: those its sources share; else None (the
    installed ones)."""
    m = JOB_URL.search(request.path)
    try:
        key = m.group(1) if m else request.GET.get("key") if "/locus/" in request.path else None
        if key:
            return (weights(folder(key)) or {}).get("tiers")
        if "/panel/" in request.path:
            from . import panel
            d = panel._folder(request)
            return shared_cuts(read_json(d / "panel.json").get("sources", [])) if d else None
        p = re.search(r"/projects/([^/]+)/(\d+)/", request.path)
        if p:
            from . import projects
            return read_json(projects.root() / p.group(1) / f"v{int(p.group(2))}" / "meta.json").get("cuts")
    except (OSError, ValueError, yaml.YAMLError):
        return None
    return None


def shared_cuts(sources):
    """The cut-offs a Design panel's sources were scored with when they all share them, else None (the installed ones;
    each source then names its own rules)."""
    held = {tuple(x.get("cuts") or figures.default_cuts()) for x in sources}
    return list(held.pop()) if len(held) == 1 else None


SV_WORDING = [  # (pattern, replacement): an SV job's pages, written for SNPs; the site's name and other SNP things stay
    (r"\ba SNP\b", "an SV"), (r"\bA SNP\b", "An SV"), (r"\bSNP locus\b", "SV"), (r"\bSNP's\b", "SV's"),
    (r"(?<!published )(?<!Functional )(?<!public )(?<!score )\bSNPs\b(?! (?:portal|chip|panel))", "SVs"),
    (r"(?<!published )(?<!Functional )\bSNP\b(?! (?:portal|chip|panel|list|names|ids?\b))", "SV")]


def sv_wording(request):
    """SV_WORDING for the pages of an SV job (/results/<key>/...), else []."""
    m = JOB_URL.search(request.path)
    if not m:
        return []
    try:
        kind = read_json(folder(m.group(1)) / "job.json").get("input_kind")
    except ValueError:
        return []
    return [(re.compile(a), b) for a, b in SV_WORDING] if kind == "sv" else []


def results_dir():
    d = Path(setting("SNPPORTAL_RESULTS_DIR", Path(tempfile.gettempdir()) / "snpportal"))
    if not d.is_dir():
        d.mkdir(mode=0o700, parents=True, exist_ok=True)
    if d.stat().st_mode & 0o077:  # e.g. made by an older version: only the server's user may list results
        d.chmod(0o700)
    return d.resolve()


def folder(key):
    return results_dir() / str(uuid.UUID(str(key)))


def job_ref(key):
    """Short hash of a job key for log lines (the key itself is the private link to the results)."""
    return hashlib.sha256(str(key).encode()).hexdigest()[:8]


def utc(t=None):
    return datetime.fromtimestamp(time.time() if t is None else t, timezone.utc).strftime("%Y-%m-%d %H:%M UTC")


def limits():
    return {"threads": int(setting("SNPPORTAL_DUCKDB_THREADS", 2)), "memory_limit": str(setting("SNPPORTAL_DUCKDB_MEMORY", "2GB"))}


def connect(read=(), write=None):
    """DuckDB connection for portal queries that may read files only under `read` (and write under `write`), with
    SNPPORTAL_DUCKDB_THREADS (2) and SNPPORTAL_DUCKDB_MEMORY (2GB). Uses snpscore.connect() (the sandbox) when this
    snpscore has it. Every connection, also a read-only one (a sort or export of a 1.6M-row result needs more than
    2GB), spills into results/.spill-<uuid>, which DuckDB makes when needed and removes on close: never into the job
    folder, which 'Delete now' or cleanup() may remove while a request runs."""
    if hasattr(snpscore, "connect"):
        spill = results_dir() / f".spill-{uuid.uuid4().hex}"
        return snpscore.connect(read_dirs=[*read, *([write] if write else [])], write_dir=spill, **limits())
    return duckdb.connect(config=limits())


# ---- release files, cached by path and mtime ----

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


@lru_cache(maxsize=64)
def _cached(kind, path, mtime):
    p = Path(path)
    if kind == "weights":
        w = snpscore.load_weights(p)
        if w and "presets" in w:
            w["presets"] = Presets(w["presets"])
        return w
    return sha256(p) if kind == "sha256" else json.loads(p.read_text())


def _file(kind, path):
    path = Path(path)
    return _cached(kind, str(path), path.stat().st_mtime) if path.exists() else None


def manifest(where=None):
    """manifest.json of a job's snapshot folder, or of the current release ({} if missing)."""
    return _file("json", Path(where or release()) / "manifest.json") or {}


def weights(where=None):
    """weights.yaml of a job's snapshot folder, or snpscore's current one (None if missing); its presets also take
    Active-in keys (Presets)."""
    return _file("weights", Path(where) / "weights.yaml" if where else snpscore.score.WEIGHTS)


def score_layers(where=None):
    """[(name, label)] of the per-variant score layers (layers.yaml format variant_scores, ROADMAP I15) of a job's
    snapshot or the current release; the label is the layer's `label`, else its name."""
    return [(layer["name"], layer.get("label") or layer["name"]) for layer in manifest(where).get("layers", [])
            if layer.get("format") == "variant_scores"]


def score_words(where=None):
    """{layer name: (up, down, reference)}: how a score layer's signed effect and its percentile read. `direction` in
    layers.yaml names what the alt allele is predicted to be when the effect is above and below zero (ChromBPNet:
    'more accessible', 'less accessible'), `reference` the set the percentile ranks among."""
    out = {}
    for layer in manifest(where).get("layers", []):
        if layer.get("format") == "variant_scores":
            words = layer.get("direction") or []
            up, down = words if len(words) == 2 else ("higher", "lower")
            out[layer["name"]] = (str(up), str(down), str(layer.get("reference") or "the variants scored"))
    return out


def release_info():
    """Version, assembly, build date, manifest sha256 and synthetic layers of the current release."""
    m = manifest()
    return {"version": m.get("version", "none"), "assembly": m.get("assembly", "Ssal_v3.1"), "created": m.get("created"),
            "sha256": _file("sha256", release() / "manifest.json"), "layers": m.get("layers", []),
            "known_loci": (release() / "catalog" / "known_loci.tsv").exists(),
            "synthetic": [layer["name"] for layer in m.get("layers", []) if layer.get("synthetic")]}


def release_changed(job):
    """True when the current release's manifest or snpscore's weights differ from the job's snapshot (the rules it
    started from: its own weights and score bands are no change of release)."""
    return (job.get("manifest_sha256"), job.get("rules_sha256") or job.get("weights_sha256")) != (
        _file("sha256", release() / "manifest.json"), _file("sha256", snpscore.score.WEIGHTS))


def presets(where=None):
    """[(value, label)] of the condition sets a page's Conditions menu offers: all conditions, then one per tissue
    (each has stored tiers). Never a phenotype: the portal names sample conditions only."""
    return [("all", trait_label("all"))] + [(t, trait_label(t)) for t in TISSUES] if weights(where) else []


def trait_label(trait):
    """The conditions tiers count, as people read them: 'all conditions', 'brain + gonad (mature females)'. A
    weights.yaml preset name (older links, job.json) reads as its tissues."""
    sel = selection(trait if trait == "all" or selection(trait) else _as_key(trait))
    if sel and trait != "all":
        tissues, maturity, sex = sel
        who = " ".join(x.lower() for x in (maturity, sex and f"{sex}s") if x)
        return " + ".join(figures.tissue_name(t).lower() for t in tissues) + (f" ({who})" if who else "")
    return "all conditions"


def _as_key(name, presets=None):
    """The Active-in key of a weights.yaml preset name ('maturation' -> 'Brain+Gonad'), 'all' for 'all' or unknown."""
    if name == "all":
        return "all"
    try:
        presets = presets if presets is not None else (weights() or {}).get("presets") or {}
    except OSError:  # no release configured
        presets = {}
    if not dict.__contains__(presets, name):
        return "all"
    tissues = selection_of(name, presets)[0]
    return "all" if len(tissues) == len(TISSUES) else selection_key(tissues)


# ---- traits: the conditions tiers score against. A weights.yaml preset, or the Table's Active-in selection of
# tissues, maturity and sex, written as a key: tissues joined by '+', then optionally '.Immature' or '.Mature' and
# '.Female' or '.Male' ('Brain+Gonad.Mature.Female'). URLs carry ?trait=; a key with the same conditions as a named
# preset becomes that preset, whose tiers are stored; other keys are scored once per job (trait_tiers). ----

TISSUES = ("Brain", "Gonad", "Liver", "Muscle", "Gill", "HeadKidney", "Embryo")  # Embryo: the 5 DevMap stages (no maturity
# or sex); HeadKidney: the ImmunoMap's three treatments (no maturity or sex either)
MATURITIES, SEXES = ("Immature", "Mature"), ("Female", "Male")
STAGES = ("LateBlastulation", "MidGastrulation", "EarlySomitogenesis", "MidSomitogenesis", "LateSomitogenesis")
CONDITIONS = snpscore.score.CHROMATIN_CONDITIONS


def preset_tissue(name):
    """The tissue key of a single-tissue preset name ('head_kidney' -> 'HeadKidney'), else None."""
    key = "".join(w.capitalize() for w in name.split("_"))
    return key if key in TISSUES else None


def selection(key):
    """(tissues, maturity, sex) of an Active-in key (None = both), or None when `key` is not one. A typed URL's '+'
    arrives as a space: either joins tissues."""
    head, *rest = str(key or "").replace(" ", "+").split(".")
    tissues = head.split("+")
    maturity, sex = next((x for x in rest if x in MATURITIES), None), next((x for x in rest if x in SEXES), None)
    if not head or not set(tissues) <= set(TISSUES) or len(set(tissues)) < len(tissues) \
            or len(rest) != (maturity is not None) + (sex is not None):
        return None
    return [t for t in TISSUES if t in tissues], maturity, sex


def selection_key(tissues, maturity=None, sex=None):
    """The Active-in key of a selection; no tissue means all of them."""
    tissues = [t for t in TISSUES if t in tissues] or list(TISSUES)
    return "+".join(tissues) + "".join(f".{x}" for x in (maturity, sex) if x in MATURITIES + SEXES)


def selection_prefixes(key):
    """An Active-in key's condition prefixes, as weights.yaml presets list them; None when `key` is not one."""
    sel = selection(key)
    if sel is None:
        return None
    tissues, maturity, sex = sel
    out = []
    for t in tissues:
        if t == "Embryo":
            out += STAGES
        elif sex:
            out += [f"{t}_{m}_{sex}" for m in ([maturity] if maturity else MATURITIES)]
        else:
            out.append(f"{t}_{maturity}" if maturity else t)
    return out


class Presets(dict):
    """weights.yaml presets that also take Active-in keys (as their condition prefixes, so snpscore scores them like
    any preset); iterating gives only the named presets."""

    def __contains__(self, key):
        return dict.__contains__(self, key) or selection(key) is not None

    def __missing__(self, key):
        prefixes = selection_prefixes(key)
        if prefixes is None:
            raise KeyError(key)
        return prefixes

    def get(self, key, default=None):
        return self[key] if key in self else default


def conditions_in(prefixes):
    return {c for c in CONDITIONS if not prefixes or c.startswith(tuple(prefixes))}


def canonical(trait, presets):
    """`trait` as URLs carry it: an Active-in key in one spelling ('Brain+Gonad', tissues in order), or 'all'. A preset
    name of older links becomes the key of its tissues."""
    if trait == "all" or trait not in presets:
        return "all"
    key = selection_key(*selection(trait)) if selection(trait) else _as_key(trait, presets)
    return "all" if key == "all" or conditions_in(presets[key]) == set(CONDITIONS) else key


def cli_trait(trait):
    """snpscore's --trait for these conditions: 'all' or a single tissue's preset; None for any other set."""
    w = weights() or {}
    name = stored_preset(canonical(trait, w["presets"]), w["presets"]) if w.get("presets") else None
    return name if name and (name == "all" or preset_tissue(name)) else None


def stored_preset(trait, presets):
    """The weights.yaml preset whose stored tiers (tiers.parquet, summary.json, the pool) are those of the Active-in
    key `trait`: the same conditions, single tissues first; None when no preset has them."""
    if trait == "all":
        return "all" if dict.__contains__(presets, "all") else None
    wanted = conditions_in(presets[trait])
    names = sorted(presets, key=lambda p: not preset_tissue(p))
    return next((p for p in names if conditions_in(presets[p]) == wanted), None)


def selection_of(trait, presets):
    """(tissues, maturity, sex) of `trait`; a named preset covers whole tissues."""
    sel = selection(trait)
    if sel:
        return sel
    conditions = conditions_in(presets.get(trait, []))
    return [t for t in TISSUES if conditions & conditions_in(selection_prefixes(t))], None, None


def trait_tiers(d, w, trait):
    """(file, suffix) holding a job's tier columns (<column>__<suffix>): tiers.parquet under the stored preset with the
    conditions of `trait` (always 'all' in the portal). (None, None) for jobs made before tiers.parquet."""
    if not (d / "tiers.parquet").exists():
        return None, None
    return d / "tiers.parquet", stored_preset(trait, w["presets"]) or "all"


# ---- job.json ----

def _write_json(path, data):
    """Write JSON atomically (temp file + os.replace), mode 0600."""
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=".tmp-")
    with os.fdopen(fd, "w") as f:
        json.dump(data, f, indent=1, default=str)
    os.replace(tmp, path)


def read(key):
    try:
        return json.loads((folder(key) / "job.json").read_text())
    except (FileNotFoundError, ValueError):
        return None


def update(key, **changes):
    """Merge changes into job.json; returns the job, or None if it has been deleted."""
    with _lock:
        job = read(key)
        if job is None:
            return None
        job.update(changes)
        try:
            _write_json(folder(key) / "job.json", job)
        except FileNotFoundError:
            return None
        return job


def status(key):
    """job.json, or None if expired or deleted. A queued or running job without a heartbeat for STALE seconds
    (the server restarted) is marked failed."""
    job = read(key)
    if job and job["state"] in ("queued", "running") and time.time() - job["heartbeat"] > STALE:
        job = update(key, state="failed", error_code="stale",
                     error="The server restarted while this list was being scored. Please upload it again.")
        log.warning("job_stale job_ref=%s", job_ref(key))
    return job


MAX_SNPS = 5_000_000  # SNPs a list may have (SNPPORTAL_MAX_SNPS; G, 2026-11-27, from users: 5M, the 300 MB file limit kept)
MAX_PANEL_SNPS = 150_000  # SNPs a Design panel may hold (SNPPORTAL_MAX_PANEL_SNPS; G, 2026-11-27, from users)
FOREVER = 10 * 365 * 86400  # cookie lifetime on a local install, where results and panels stay until deleted


def local():
    """True when the portal runs on the user's own computer (salmo-snp serve sets SNPPORTAL_LOCAL): nothing expires and
    nothing is shared, and the pages say so."""
    return bool(setting("SNPPORTAL_LOCAL", False))


def keep_seconds():
    """How long results and Design panels are kept: SNPPORTAL_KEEP_HOURS (24), or None (until deleted) when local()."""
    return None if local() else 3600 * float(setting("SNPPORTAL_KEEP_HOURS", 24))


def expires(key):
    """Unix time when cleanup() will delete the job, or None when it is kept until deleted (local())."""
    keep = keep_seconds()
    return None if keep is None else (folder(key) / "job.json").stat().st_mtime + keep


def deleted_after(key):
    """'Deleted after <time>' for a result page's meta line on a server; None on a local install, where the Score page
    says once that results stay until deleted (G, 2026-11-27: the pages don't repeat it)."""
    when = expires(key)
    return None if when is None else f"Deleted after {utc(when)}"


# ---- creating and running jobs ----

def executor():
    """The module-level pool (SNPPORTAL_WORKERS threads, default 1), or None to run jobs inline (WORKERS = 0)."""
    global _executor
    workers = int(setting("SNPPORTAL_WORKERS", 1))
    if workers <= 0:
        return None
    with _lock:
        if _executor is None:
            _executor = ThreadPoolExecutor(workers, thread_name_prefix="snpportal-job")
            threading.Thread(target=_beat, name="snpportal-heartbeat", daemon=True).start()
    return _executor


def _beat():
    """Keep the heartbeat of this process's queued and running jobs fresh, so status() can spot lost ones."""
    while True:
        time.sleep(30)
        for key in list(_queued | _running):
            update(key, heartbeat=time.time())


def position_choices():
    """[(value, label)] of the assemblies an upload's positions may be on, for this release: its own ('' ), each
    assembly its liftover tables convert from (I19: icsasg_v2, fsalsal1) and, with flank keys, any other one placed by
    flank sequence (I18: 'flank')."""
    from snpscore.annotate import conversions
    m = manifest()
    own = m.get("assembly", "Ssal_v3.1")
    out = [("", f"{own} (as is)")] + [(k, f"{v['label']} (converted to {own})") for k, v in conversions(m).items()
                                      if (release() / v["file"]).exists()]
    if (release() / "flank_keys.parquet").exists():
        out.append(("flank", "another assembly (placed by flank sequence)"))
    return out


def create(src, suffix, input_kind="snps", preset="all", label="", input_format=None, synthetic=False, move=True,
           positions=None, weights=None, cuts=None, conditions=None):
    """Make a job from the input file `src` (moved into the job folder, or copied if move=False) and queue it.
    `positions` (a position_choices value): the input's positions are on another assembly. `weights` {term: weight}:
    the user's own evidence weights (parse_weights) over the release's; `cuts`: their own score-band cut-offs
    (parse_cuts; None: from the public SNPs, tier_cuts); `conditions`: the chromatin conditions whose states count
    (parse_conditions; None: all of them). Returns the key. Raises QueueFull before creating anything when MAX_QUEUED
    jobs are already waiting."""
    if executor() is not None and len(_queued) >= MAX_QUEUED:
        raise QueueFull()
    key = uuid.uuid4()
    d = folder(key)
    d.mkdir(mode=0o700)
    for kept in (release() / "manifest.json", snpscore.score.WEIGHTS):  # the job keeps the data and rules it was scored with
        if kept.exists():
            shutil.copyfile(kept, d / kept.name)
    rules = sha256(d / "weights.yaml") if (d / "weights.yaml").exists() else None  # snpscore's, before the user's own
    if weights or cuts or conditions:
        set_weights(d, weights or {}, cuts, conditions)
    (os.replace if move else shutil.copyfile)(src, d / f"input{suffix}")
    lock_down(d)
    now = time.time()
    snapshot = manifest(d)
    _write_json(d / "job.json", {
        "state": "queued", "stage": "queued", "n_rows": None, "label": label, "preset": preset,
        "input_kind": input_kind, "input_format": input_format or suffix.lstrip(".").replace(".gz", ""),
        "input_suffix": suffix, "input_sha256": sha256(d / f"input{suffix}"),
        "synthetic_input": bool(synthetic), "synthetic_layers": [x["name"] for x in snapshot.get("layers", []) if x.get("synthetic")],
        "release": snapshot.get("version"), "assembly": snapshot.get("assembly", "Ssal_v3.1"),
        "manifest_sha256": sha256(d / "manifest.json") if (d / "manifest.json").exists() else None,
        "weights_sha256": sha256(d / "weights.yaml") if (d / "weights.yaml").exists() else None, "rules_sha256": rules,
        **({"weights_custom": custom_weights(d)} if weights else {}), **({"cuts": {"now": cuts, "source": "own"}} if cuts else {}),
        **({"conditions": custom_conditions(d)} if conditions else {}),
        "snpscore_version": _version("snpscore"), "duckdb_version": duckdb.__version__,
        "created": now, "created_utc": utc(now), "started": None, "heartbeat": now, "timings": {},
        "error_code": None, "error": None, **({"positions": positions} if positions and positions in dict(position_choices()) else {}),
    })
    log.info("job_created job_ref=%s kind=%s", job_ref(key), input_kind)
    submit(key)
    return key


def submit(key, step=None):
    """Queue a created job on the pool, or run it now when SNPPORTAL_WORKERS = 0. `step`: what to run (_run: score
    it; _retier: tier it again with new weights)."""
    pool = executor()
    if pool is None:
        run(key, step)
    else:
        _queued.add(str(key))
        pool.submit(run, key, step)


def run(key, step=None):
    """Annotate a job's input, precompute tiers for every preset and write summary.json (or `step`). Runs on the pool
    (or inline), reading the release the job was created with (I17); never raises: failures end in state 'failed'
    with an error_code and a message for the user."""
    try:
        own = release_for(read_json(folder(key) / "job.json").get("release"))
    except ValueError:
        own = None
    token = _current.set(own or _current.get())
    try:
        (step or _run)(key)
    finally:
        _current.reset(token)


def _run(key):
    key = str(key)
    with _lock:
        _queued.discard(key)
        _running.add(key)
    d, t0 = folder(key), time.time()
    current, timings = {"stage": "reading", "t": t0}, {}

    def progress(stage):  # also passed to snpscore.annotate, which reports stage names only
        now = time.time()
        timings[current["stage"]] = round(now - current["t"], 2)
        current.update(stage=stage, t=now)
        if update(key, stage=stage, heartbeat=now, timings=timings) is None:
            raise Deleted()

    try:
        job = update(key, state="running", stage="reading", started=t0, heartbeat=t0)
        if job is None:
            return
        src = d / f"input{job['input_suffix']}"
        gwas = job.get("input_kind") == "gwas"
        if gwas:  # GWAS summary statistics (P7.1): sumstats.parquet + gwas.json; annotate gets their positions and alleles
            from snpscore import gwas as sumstats
            src = sumstats.prepare(src, release(), d, max_snps=int(setting("SNPPORTAL_MAX_SNPS", MAX_SNPS)), **limits())
        _annotate(src, d, progress)
        src.unlink(missing_ok=True)
        progress("tiers")
        scores = tier_cuts(key, d)  # the user's own cut-offs, or with their own weights those from the public SNPs
        n = precompute(d)
        if custom(d):  # scored with the user's own rules: the public background's tiers under them too
            public_tiers(d, scores)
        validation, extra = read_json(d / "validation.json"), {}
        if gwas:  # gwas.parquet: the statistics with alleles turned to Ssal_v3.1, joined to the result's rows
            progress("association")
            validation = sumstats.attach(d, **limits())
            extra["synthetic_input"] = bool(job.get("synthetic_input") or validation.get("synthetic"))
        progress("done")
        fmt = validation.get("input_format") or validation.get("format") or job["input_format"]
        update(key, state="done", n_rows=n, input_format=fmt, timings=timings, **extra)
        log.info("job_done job_ref=%s n_rows=%s seconds=%.1f", job_ref(key), n, time.time() - t0)
    except Deleted:
        log.info("job_deleted job_ref=%s", job_ref(key))
    except (InputError, snpscore.InputError, duckdb.Error) as e:  # snpscore's messages say what is wrong and the fix;
        error = user_message(e) if isinstance(e, duckdb.Error) else str(e)[:2000]  # DuckDB's may quote paths or rows
        update(key, state="failed", error_code="invalid_input", error=error)
        log.info("job_failed job_ref=%s error_code=invalid_input exception=%s", job_ref(key), type(e).__name__)
    except Exception as e:  # noqa: BLE001 - a worker must never die; the message may hold content, so log the type only
        update(key, state="failed", error_code="internal",
               error="Something went wrong while scoring this list. Please try again, or contact us if it keeps happening.")
        log.error("job_failed job_ref=%s error_code=internal exception=%s", job_ref(key), type(e).__name__)
    finally:
        with _lock:
            _running.discard(key)
            deleted = key in _deleted
            _deleted.discard(key)
        if deleted:  # 'Delete now' came while this ran: its DuckDB connections (spilling into d) are closed by now
            gc.collect()
            shutil.rmtree(d, ignore_errors=True)
        else:
            for p in d.glob("input*"):
                p.unlink(missing_ok=True)
            try:
                lock_down(d)  # also after a failure: validation.json and rejects.tsv hold the user's rows
            except FileNotFoundError:  # deleted meanwhile
                pass


def _annotate(src, d, progress):
    """snpscore.annotate into result.parquet, passing progress=, max_snps= and the DuckDB limits when this snpscore
    supports them (else the portal counts rows itself); its <stem>.validation.json and <stem>.rejects.tsv (when
    written) become validation.json and rejects.tsv."""
    params = inspect.signature(snpscore.annotate).parameters
    cap = int(setting("SNPPORTAL_MAX_SNPS", MAX_SNPS))
    job = read_json(d / "job.json")
    if job.get("input_kind") == "sv":  # structural variants: each scored by what it overlaps
        try:
            snpscore.annotate_svs(src, release(), d / "result.parquet", progress=progress, max_svs=cap, **limits())
        finally:
            for name in ("validation.json", "rejects.tsv"):
                if (d / f"result.{name}").exists():
                    os.replace(d / f"result.{name}", d / name)
        return
    kwargs = {k: v for k, v in [("progress", progress), ("max_snps", cap), *limits().items()] if k in params}
    positions = job.get("positions")  # I18, I19: positions on another assembly
    if positions == "flank":
        kwargs["place_by_flank"] = True
    elif positions:
        kwargs["lift_from"] = positions
    if "max_snps" not in params:
        check_rows(src, cap)
    try:
        snpscore.annotate(src, release(), d / "result.parquet", **kwargs)
    finally:
        for name in ("validation.json", "rejects.tsv"):
            if (d / f"result.{name}").exists():
                os.replace(d / f"result.{name}", d / name)


def precompute(d):
    """tiers.parquet: file_row_number plus tier__<preset>, tier_score__<preset>, tier_evidence__<preset> (and
    tier_terms__<preset>) for every named preset in the job's weights.yaml; and summary.json. Returns the row count."""
    con = connect([d], d)
    con.execute(f"CREATE VIEW r AS SELECT * FROM read_parquet('{d / 'result.parquet'}', file_row_number=true)")
    columns = [c for c, in con.execute("SELECT column_name FROM (DESCRIBE r)").fetchall()]
    n = con.execute("SELECT count(*) FROM r").fetchone()[0]
    w = snpscore.load_weights(d / "weights.yaml")
    if w and w.get("presets"):
        # A chain of projections, one per preset, each renaming its tier columns to <column>__<preset>: one streaming
        # pass with no joins, so 1.6M SNPs fit the 2 GB DuckDB limit. scored() replaces any tier columns it is given.
        view, cols, stored, picked = "r", columns, [], None
        for i, preset in enumerate(w["presets"]):
            sql = scored_sql(view, w, cols, preset, d)
            if picked is None:  # the tier columns this snpscore adds
                picked = [c for c, in con.execute(f"SELECT column_name FROM (DESCRIBE ({sql}))").fetchall() if c in TIER_COLUMNS]
            renamed = [f"{c}__{preset}" for c in picked]
            con.execute(f"CREATE VIEW c{i} AS SELECT * EXCLUDE ({', '.join(picked)}), "
                        + ", ".join(f"{c} AS {ident(r)}" for c, r in zip(picked, renamed)) + f" FROM ({sql})")
            view, cols, stored = f"c{i}", [c for c in cols if c not in TIER_COLUMNS] + renamed, stored + renamed
        tmp = d / f".tiers-{uuid.uuid4().hex}.parquet"  # replaced in one step: a rescore never shows half a file
        con.execute(f"COPY (SELECT file_row_number, {', '.join(map(ident, stored))} FROM {view}) "
                    f"TO '{tmp}' (FORMAT parquet)")
        os.replace(tmp, d / "tiers.parquet")
    _write_json(d / "summary.json", summarise(con, d, columns, w))
    return n


# ---- summary.json: everything the Overview tab shows, so it never scans the result ----

SUMMARY_VERSION = 4  # 3: molQTL count and assay reasons; 4: MAF bins with the Table filter's edges
REGION_GROUPS = {  # region filter / figure group -> SQL condition on region_class (the rest is 'other')
    "coding": "region_class IN ('CDS', 'splice_region')", "UTR": "region_class LIKE '%UTR'",
    "exon": "region_class = 'exon'", "intron": "region_class = 'intron'", "intergenic": "region_class IS NULL"}
MAF_BIN = 0.05  # histogram bin width; MAF >= 0.05 is the 'common' KPI


def region_sql(columns):
    """SQL giving a SNP's REGION_GROUPS key (NULL without region_class)."""
    if "region_class" not in columns:
        return "NULL"
    return "CASE " + " ".join(f"WHEN {cond} THEN '{g}'" for g, cond in REGION_GROUPS.items()) + " ELSE 'other' END"


def maf_sql(columns):
    """(SQL for a SNP's minor allele frequency, its source): the user's maf or af column, else the public AF layer."""
    for name, source in (("maf", "yours"), ("af", "yours"), ("public_af_maf", "public")):
        if name in columns:
            x = f"TRY_CAST({ident(name)} AS DOUBLE)"
            return f"least({x}, 1 - {x})", source
    return None, None


def summarise(con, d, columns, w):
    """summary.json for a job: n_rows, and per preset: tier counts, region group x tier, chromosome x tier, 1 Mb bins
    ([chrom, bin, n tier 1..4], bin = (pos - 1) // 1e6) and evidence term x tier. Preset-free: SNPs active per
    condition, MAF histogram, assay status and reasons ({reason: {status: n}}, with leading and trailing numbers
    stripped: 'GC 0.72' counts as 'GC'), known loci and molQTL leads. Needs view `r` (result.parquet with
    file_row_number) and tiers.parquet."""
    n = con.execute("SELECT count(*) FROM r").fetchone()[0]
    s = {"version": SUMMARY_VERSION, "n_rows": n, "tiers": {}}
    if (d / "tiers.parquet").exists() and (w or {}).get("presets"):
        parts = _trait_parts(con, d / "tiers.parquet", list(w["presets"]), columns)
        if parts["tiers"]:
            s.update(parts)

    # One pass over the result for the per-condition activity, known loci and molQTL leads.
    counts = []  # (summary key, name, SQL condition)
    conditions = [c[len("chromatin_"):] for c in columns if c.startswith("chromatin_") and c not in snpscore.score.NOT_CONDITIONS]
    if w and conditions:
        active = ", ".join(lit(x) for x in w.get("active_states", [])) or "NULL"
        counts += [("conditions", c, f"{ident('chromatin_' + c)} IN ({active})") for c in conditions]
        s["active_states"] = list(w.get("active_states", []))
    if "known_locus" in columns:
        counts.append(("counts", "known", "known_locus IS NOT NULL"))
    if "molqtl" in columns:
        counts.append(("counts", "molqtl", "coalesce(molqtl, false)"))
    if counts:
        values = con.execute("SELECT " + ", ".join(f"count(*) FILTER (WHERE {cond})" for _, _, cond in counts) + " FROM r").fetchone()
        for (key, name, _), k in zip(counts, values):
            s.setdefault(key, {})[name] = k
    maf, source = maf_sql(columns)
    if maf:
        # the pool's bins (snpscore.pool.maf_bin_sql): each holds exactly the rows its bar's Table filter (m >= 0.15) keeps
        hist = dict(con.execute(f"SELECT {maf_bin_sql('m')}, count(*) FROM (SELECT {maf} AS m FROM r) GROUP BY 1").fetchall())
        s["maf"] = {"source": source, "width": MAF_BIN, "missing": hist.pop(None, 0),
                    "bins": [hist.get(i, 0) for i in range(round(0.5 / MAF_BIN))]}
    if "assay_status" in columns:
        s["assay"] = dict(con.execute("SELECT coalesce(assay_status, 'not_checked'), count(*) FROM r GROUP BY 1 ORDER BY 1").fetchall())
    if "assay_reasons" in columns and "assay_status" in columns:
        s["assay_reasons"] = {}
        for reason, status, k in con.execute("""
                SELECT trim(regexp_replace(regexp_replace(x, '^[0-9]+ ', ''), '( +[0-9.+-]+)+$', '')), status, count(*) FROM (
                    SELECT unnest(string_split(assay_reasons, '; ')) AS x, coalesce(assay_status, 'not_checked') AS status
                    FROM r WHERE assay_reasons IS NOT NULL AND coalesce(assay_status, '') <> 'pass') GROUP BY ALL ORDER BY ALL""").fetchall():
            s["assay_reasons"].setdefault(reason, {})[status] = k
    return s


def _trait_parts(con, tiers, names, columns):
    """summary.json's per-trait parts for the traits `names` whose tier columns (<column>__<name>) the `tiers` file
    has: tier counts, region group x tier, chromosome x tier, 1 Mb bins ([chrom, bin, n tier 1..4], bin = (pos - 1)
    // 1e6) and evidence term x tier. Needs view `r`."""
    out = {k: {} for k in ("tiers", "region_tiers", "chrom_tiers", "bins", "terms")}
    stored = [c for c, in con.execute(f"SELECT column_name FROM (DESCRIBE SELECT * FROM read_parquet('{tiers}'))").fetchall()]
    names = [p for p in names if f"tier__{p}" in stored]
    if not names:
        return out
    con.execute(f"CREATE OR REPLACE TEMP TABLE s AS SELECT r.chrom, (r.pos - 1) // 1000000 AS bin, {region_sql(columns)} AS region, "
                + ", ".join(f"t.{ident('tier__' + p)}" for p in names)
                + f" FROM r JOIN read_parquet('{tiers}') t USING (file_row_number)")
    for p in names:
        t = ident("tier__" + p)
        rows = con.execute(f"SELECT GROUPING(region, chrom, bin), region, chrom, bin, {t}, count(*) FROM s GROUP BY GROUPING SETS "
                           f"(({t}), (region, {t}), (chrom, {t}), (chrom, bin, {t})) ORDER BY TRY_CAST(chrom AS INTEGER), chrom, bin, {t}").fetchall()
        bins = {}
        out["tiers"][p], out["region_tiers"][p], out["chrom_tiers"][p] = {}, {}, {}
        for g, region, chrom, b, tier, k in rows:  # GROUPING bits: region, chrom, bin (1 = summed over)
            if g == 7:
                out["tiers"][p][str(tier)] = k
            elif g == 3:
                if region:  # NULL without a region_class column
                    out["region_tiers"][p].setdefault(region, {})[str(tier)] = k
            elif g == 5:
                out["chrom_tiers"][p].setdefault(chrom, {})[str(tier)] = k
            else:
                bins.setdefault((chrom, b), [chrom, b, 0, 0, 0, 0])[1 + min(max(tier, 1), 4)] = k
        out["bins"][p] = list(bins.values())
        if f"tier_terms__{p}" in stored:  # group by the list of terms first: few distinct lists, then unnest
            out["terms"][p] = {}
            for term, tier, k in con.execute(
                    f"SELECT term, tier, sum(k)::BIGINT FROM (SELECT unnest(terms) AS term, tier, k FROM ("
                    f"SELECT list_transform({ident('tier_terms__' + p)}, lambda x: x.term) AS terms, {t} AS tier, count(*) AS k "
                    f"FROM read_parquet('{tiers}') GROUP BY ALL)) GROUP BY ALL ORDER BY ALL").fetchall():
                out["terms"][p].setdefault(term, {})[str(tier)] = k
    return out


def refresh_summary(d):
    """Rebuild a job's summary.json (one made before SUMMARY_VERSION) and return it."""
    con = connect([d], d)
    con.execute(f"CREATE VIEW r AS SELECT * FROM read_parquet('{d / 'result.parquet'}', file_row_number=true)")
    columns = [c for c, in con.execute("SELECT column_name FROM (DESCRIBE r)").fetchall()]
    s = summarise(con, d, columns, snpscore.load_weights(d / "weights.yaml"))
    _write_json(d / "summary.json", s)
    return s


def scored_sql(table, w, columns, preset, d):
    """snpscore.scored() for a job, telling it the snapshot's synthetic layers (which never count) when it can."""
    synthetic = [x["name"] for x in manifest(d).get("layers", []) if x.get("synthetic")]
    if "synthetic" in inspect.signature(snpscore.scored).parameters:
        return snpscore.scored(table, w, columns, preset, synthetic=synthetic)
    return snpscore.scored(table, w, columns, preset)


# ---- the user's own weights (G, 2026-11-27): a weight per kind of evidence, 0 = not counted, chosen on the Score page
# or in the Table; and the cut-offs between the score bands (G, 2026-11-27: users may set them, the default based on the
# public SNPs). A job keeps the rules it was first scored with as weights.default.yaml and its own in weights.yaml,
# which every page, download and report reads; the state lists and other rules stay weights.yaml's.

WEIGHT_TERMS = (  # (weights.yaml term, the release layer it needs, its name on the pages), in the controls' order
    ("active", "chromatin", "Active in a counted condition"),
    ("active_elsewhere", "chromatin", "Active only in other conditions"),  # fires only when conditions are chosen
    ("weak", "chromatin", "Weak state, active in none of them"),
    ("coding", "region", "CDS: protein change or unknown"),
    ("synonymous", "region", "CDS: synonymous"),
    ("splice", "region", "Splice region"),
    ("utr", "region", "UTR"),
    ("constrained", "gerp", "GERP constrained"),
    ("regbuild", "regbuild", "Ensembl regulatory, no peak"),
    ("motif", "motif", "TF motif change in a peak"),
    ("summit", "summit", "Near a strong ATAC summit"),
    ("pike", "pike", "Aligns to pike"),
    ("molqtl", "molqtl", "molQTL lead"),
)
MAX_WEIGHT = 9
MAX_CUT = 99  # the highest cut-off a user may set


def weight_terms(where=None):
    """[(term, name, weight, default)] a user can set for a job folder (else the current release): the weights.yaml
    terms whose layer the release has. The default is the weight the job was first scored with."""
    w = (weights(where) or {}).get("weights") or {}
    first = (_file("weights", Path(where) / "weights.default.yaml") or {}).get("weights") if where else None
    layers = {layer["name"] for layer in manifest(where).get("layers", [])}
    return [(t, name, w[t], (first or w).get(t, w[t])) for t, layer, name in WEIGHT_TERMS if t in w and layer in layers]


def parse_weights(post, where=None):
    """{term: weight} from a form's w_<term> fields where they differ from the defaults (weight_terms); blank fields
    keep the default. Raises InputError unless each is a whole number from 0 to MAX_WEIGHT."""
    out = {}
    for term, name, _, default in weight_terms(where):
        value = str(post.get(f"w_{term}") or "").strip()
        if not value:
            continue
        if not value.isdecimal() or int(value) > MAX_WEIGHT:
            raise InputError(f"Weight of '{name}': a whole number from 0 to {MAX_WEIGHT}.")
        if int(value) != default:
            out[term] = int(value)
    return out


def parse_cuts(post):
    """The cut-offs [c1, c2, c3] of a form's cut_1, cut_2 and cut_3 fields, or None when all three are blank (they then
    come from the public SNPs: tier_cuts). Raises InputError unless they are whole numbers, each lower than the one
    before, from MAX_CUT down to 1."""
    values = [str(post.get(f"cut_{i}") or "").strip() for i in (1, 2, 3)]
    if not any(values):
        return None
    if not all(v.isdecimal() for v in values) or not MAX_CUT >= int(values[0]) > int(values[1]) > int(values[2]) >= 1:
        raise InputError(f"Score bands: three whole numbers, each lower than the one before, from {MAX_CUT} down to 1 "
                         "(or all three blank).")
    return [int(v) for v in values]


def first_rules(d):
    """The rules job folder d was first scored with: weights.default.yaml, else (never changed) weights.yaml."""
    first = d / "weights.default.yaml"
    return snpscore.load_weights(first if first.exists() else d / "weights.yaml")


def _write_weights(d, w):
    """Job folder d's weights.yaml becomes the rules `w`: the first ones byte for byte when `w` is them (kept as
    weights.default.yaml at the first change). True when it changed."""
    default, now = d / "weights.default.yaml", d / "weights.yaml"
    if w == snpscore.load_weights(now):
        return False
    if not default.exists():
        shutil.copyfile(now, default)
    fd, tmp = tempfile.mkstemp(dir=d, prefix=".tmp-")  # replaced whole: pages read it meanwhile
    with os.fdopen(fd, "wb") as f:
        f.write(default.read_bytes() if w == snpscore.load_weights(default) else
                ("# The user's own weights or score bands (snpportal), over weights.default.yaml\n"
                 + yaml.safe_dump(w, sort_keys=False)).encode())
    os.replace(tmp, now)
    return True


def set_weights(d, chosen, cuts=None, conditions=None):
    """Job folder d's weights.yaml: the rules it was first scored with, with `chosen` {term: weight} over their weights,
    `cuts` (else the first ones) as their cut-offs and `conditions` (else all) the chromatin conditions whose states
    count (G, 2026-11-28; snpscore reads its top-level `conditions` for 'all'); {}, None and None put the first file
    back byte for byte. True when it changed."""
    w = first_rules(d)
    w["weights"].update({t: int(v) for t, v in chosen.items() if t in w["weights"]})
    if cuts:
        w["tiers"] = [int(c) for c in cuts]
    if conditions:
        w["conditions"] = list(conditions)
    return _write_weights(d, w)


def set_cuts(d, cuts):
    """Only the cut-offs of job folder d's weights.yaml: `cuts`, or (None) those it was first scored with."""
    w = snpscore.load_weights(d / "weights.yaml")
    w["tiers"] = [int(c) for c in cuts] if cuts else first_rules(d)["tiers"]
    return _write_weights(d, w)


def custom_weights(d):
    """{term: [weight, default]} where job folder d's weights differ from those it was first scored with; {} if none."""
    if not (d / "weights.default.yaml").exists():
        return {}
    now = (snpscore.load_weights(d / "weights.yaml") or {}).get("weights") or {}
    first = (snpscore.load_weights(d / "weights.default.yaml") or {}).get("weights") or {}
    return {t: [now[t], first.get(t)] for t in now if now[t] != first.get(t)}


def custom_cuts(d):
    """[cut-offs, the first ones] when job folder d's cut-offs differ from those it was first scored with, else None."""
    if not (d / "weights.default.yaml").exists():
        return None
    now, first = (snpscore.load_weights(d / "weights.yaml") or {}).get("tiers"), first_rules(d).get("tiers")
    return [now, first] if now != first else None


def custom_conditions(d):
    """The chromatin conditions job folder d's states count when the user chose them (G, 2026-11-28), else None (all)."""
    return list((snpscore.load_weights(d / "weights.yaml") or {}).get("conditions") or []) or None


def custom(d):
    """True when job folder d is tiered with rules of the user's (weights, cut-offs or conditions) instead of its first
    ones."""
    return bool(custom_weights(d) or custom_cuts(d) or custom_conditions(d))


# ---- the chromatin conditions whose states count (G, 2026-11-28: "selecting which biological condition we wish to have
# the function states count ... similar to the column filter of the chromatin column"): tissues, maturity and sex, as
# the Table's Chromatin filter chooses them; all of them by default. A rule, kept in the job's weights.yaml like the
# weights, so every page, download and the public SNPs' cut-offs follow it. ----

def chromatin_conditions(where=None):
    """The chromatin conditions of a job folder's release (else the current one), in the portal's order."""
    layer = next((x for x in manifest(where).get("layers", []) if x["name"] == "chromatin"), {})
    found = [c for c in layer.get("columns", []) if c not in ("summary", "id")]
    return [c for c in CONDITIONS if c in found] + [c for c in found if c not in CONDITIONS]


def _choice_fields(post):
    get = post.getlist if hasattr(post, "getlist") else (lambda k: (post.get(k) or "").replace(" ", "+").split("+"))
    tissues = [t for t in get("cond_tissue") if t in TISSUES]
    maturity = post.get("cond_maturity") if post.get("cond_maturity") in MATURITIES else None
    sex = post.get("cond_sex") if post.get("cond_sex") in SEXES else None
    return tissues, maturity, sex


def parse_conditions(post, where=None):
    """The chromatin conditions a form's cond_tissue (repeated, or '+'-joined), cond_maturity and cond_sex choose, in
    order; None for all of them (nothing chosen, or a choice that covers them all). Raises InputError when the choice
    leaves no condition of the release."""
    tissues, maturity, sex = _choice_fields(post)
    every = chromatin_conditions(where)
    if not every or not (tissues or maturity or sex):
        return None
    prefixes = tuple(selection_prefixes(selection_key(tissues, maturity, sex)))
    chosen = [c for c in every if c.startswith(prefixes)]
    if not chosen:
        raise InputError("Chromatin states count in: no condition of this release is in that choice of tissue, maturity "
                         "and sex (head kidney and the embryo stages have no maturity or sex).")
    return None if len(chosen) == len(every) else chosen


def conditions_choice(chosen, every):
    """(tissues, maturity, sex) that choose exactly `chosen` among `every`, to fill the controls; the tissues alone when
    no maturity and sex give them."""
    tissues = [t for t in TISSUES if any(figures.condition_label(c)[0] == t for c in chosen)]
    for maturity in (None,) + MATURITIES:
        for sex in (None,) + SEXES:
            prefixes = tuple(selection_prefixes(selection_key(tissues, maturity, sex)))
            if [c for c in every if c.startswith(prefixes)] == list(chosen):
                return tissues, maturity, sex
    return tissues, None, None


def conditions_text(chosen, where=None):
    """'all 27 conditions' or 'brain + gonad (mature females): 4 of 27 conditions', for notes and provenance."""
    every = chromatin_conditions(where)
    if not chosen:
        return f"all {len(every)} conditions"
    tissues, maturity, sex = conditions_choice(chosen, every)
    return f"{trait_label(selection_key(tissues, maturity, sex))}: {len(chosen)} of {len(every)} conditions"


def conditions_controls(where=None, chosen=None):
    """The weights' conditions control (_weights.html): the release's tissues (ticked as `chosen` has them), maturity
    and sex, and how many conditions count; None for a release without chromatin states."""
    every = chromatin_conditions(where)
    if not every:
        return None
    tissues, maturity, sex = conditions_choice(chosen, every) if chosen else ([], None, None)
    per = {t: sum(1 for c in every if figures.condition_label(c)[0] == t) for t in TISSUES}
    return {"tissues": [(t, figures.tissue_name(t), t in tissues, per[t]) for t in TISSUES if per[t]],
            "maturity": [("", "any", not maturity)] + [(x, x.lower(), x == maturity) for x in MATURITIES],
            "sex": [("", "any", not sex)] + [(x, x.lower(), x == sex) for x in SEXES],
            "n": len(chosen or every), "of": len(every), "custom": bool(chosen)}


def weights_text(custom):
    """'Aligns to pike 1 (default 0) · ...' for a job's custom_weights."""
    names = {t: name for t, _, name in WEIGHT_TERMS}
    return " · ".join(f"{names.get(t, t)} {v} (default {first})" for t, (v, first) in custom.items())


def cuts_text(job):
    """How a job's score bands were cut, for its note and its downloads: 'your own score bands 6+ · 4–5 · 1–3 · 0
    (default 5+ · ...)', 'score bands 6+ · ..., set from the public SNPs (0.4% of them score 6+, 6.4% 4+ and 15% 1+)'
    or 'score bands at the default cut-offs'."""
    c = job.get("cuts") or {}
    if not c.get("now"):
        return "score bands at the default cut-offs"
    now = " · ".join(figures.bands(c["now"]).values())
    if c.get("source") == "own":
        return f"your own score bands {now}" + (f" (default {' · '.join(figures.bands(c['first']).values())})" if c.get("first") else "")
    if c.get("source") == "public":
        reached = [f"{share_text(x)} {v}+" for x, v in zip(c.get("shares") or [], c["now"])]
        return (f"score bands {now}, set from the public SNPs" + (f" ({reached[0].replace(' ', ' of them score ', 1)}, "
                                                                  f"{reached[1]} and {reached[2]})" if len(reached) == 3 else ""))
    return f"score bands {now}"


def rules_text(job):
    """'Chromatin states count in liver: 4 of 27 conditions; scored with your own weights: ...; score bands ...' when
    job.json says the job has rules of the user's, else ''."""
    custom, conditions = job.get("weights_custom") or {}, job.get("conditions")
    if not (custom or job.get("cuts") or conditions):
        return ""
    parts = [f"chromatin states count in {conditions_text(conditions)}"] if conditions else []  # the page's release: the job's
    if custom or job.get("cuts"):
        parts.append(("scored with your own weights: " + weights_text(custom) + "; " if custom else "scored with ") + cuts_text(job))
    text = "; ".join(parts)
    return text[0].upper() + text[1:]


def share_text(x):
    """0.0038 -> '0.4%', 0.065 -> '6.5%', 0.15 -> '15%': a share of the public SNPs, to two figures."""
    pct = 100 * float(x)
    return f"{pct:.2g}%" if pct < 10 else f"{pct:.0f}%"


def reference_shares(d=None):
    """The shares of the release's public SNPs scoring at or above each default cut-off under the default weights:
    over all conditions from its pool's background.json (about 0.38%, 6.5% and 15% in release 2026-11-25), or, when
    job folder d counts conditions of the user's, over those (a scan of the pool); None without a pool."""
    if d is not None and custom_conditions(d):
        first = {**first_rules(d), "conditions": custom_conditions(d)}
        scores = public_scores(d, first)
        total = sum((scores or {}).values())
        cuts = first.get("tiers") or figures.default_cuts()
        shares = [sum(n for s, n in scores.items() if s >= c) / total for c in cuts] if total else None
        return shares if shares and shares[0] else None
    tiers = (read_json(release() / "pool" / "background.json").get("tiers") or {}).get("all") or {}
    counts = [int((tiers.get(str(t)) or {}).get("n") or 0) for t in (1, 2, 3, 4)]
    total = sum(counts)
    return [sum(counts[:k + 1]) / total for k in range(3)] if total and counts[0] else None


def public_scores(d, rules=None):
    """{score: public SNPs} of the release's pool (its 3.4M common public sites) under job folder d's rules (or `rules`),
    over the conditions they count (2 to 3 s), or None without a pool."""
    pool = release() / "pool" / "pool.parquet"
    if not pool.exists():
        return None
    con = connect([pool.parent, d], d)
    columns = [c for c, in con.execute(f"SELECT column_name FROM (DESCRIBE SELECT * FROM read_parquet({lit(str(pool))}))").fetchall()]
    sql = scored_sql(f"read_parquet({lit(str(pool))})", rules or weights(d), columns, "all", d)
    return {int(s): int(n) for s, n in con.execute(f"SELECT tier_score, count(*) FROM ({sql}) GROUP BY 1").fetchall()}


def cuts_from_public(scores, shares):
    """The cut-offs c1 > c2 > c3 >= 1 under which the public SNPs' shares scoring at or above each come closest (by
    ratio) to `shares`, the defaults' (reference_shares): with the default weights the default cut-offs themselves.
    `scores` {score: public SNPs}; a tie keeps the higher cut-off. None when no public SNP scores 1 or more."""
    total = sum(scores.values())
    top = max(scores, default=0)
    if not total or top < 1:
        return None
    above, n = {}, 0
    for c in range(top + 1, 0, -1):  # the share of the public SNPs scoring c or more, for every cut-off up to top + 1
        n += scores.get(c, 0)
        above[c] = n / total
    miss = [{c: abs(math.log(above[c] / s)) if above[c] and s else 50.0 for c in above} for s in shares]
    best = None
    for c1 in above:  # from the highest: a tie keeps the higher cut-off
        for c2 in (c for c in above if c < c1):
            for c3 in (c for c in above if c < c2):
                cost = miss[0][c1] + miss[1][c2] + miss[2][c3]
                if best is None or cost < best[0] - 1e-12:
                    best = (cost, [c1, c2, c3])
    return best[1] if best else None


def tier_cuts(key, d):
    """Before job `key` is tiered: its cut-offs in weights.yaml, the user's own (job.json cuts.source 'own'), else
    with weights of the user's those from the public SNPs (cuts_from_public), else the first ones; and job.json's
    `cuts` saying which. Returns the public SNPs' scores when it read them (public_scores), else None."""
    job = read_json(d / "job.json")
    own = (job.get("cuts") or {}).get("source") == "own" and (job.get("cuts") or {}).get("now")
    scores = shares = picked = None
    if own:
        set_cuts(d, own)
    elif custom_weights(d):  # conditions alone keep the default cut-offs (DECISIONS #70, PROVISIONAL)
        scores, shares = public_scores(d), reference_shares(d)
        picked = cuts_from_public(scores, shares) if scores and shares else None
        set_cuts(d, picked)
    else:
        set_cuts(d, None)
    now, first = (weights(d) or {}).get("tiers"), first_rules(d).get("tiers")
    if own and (now != first or custom_weights(d)):
        record = {"now": now, "first": first, "source": "own"}
    elif picked:
        total = sum(scores.values())
        record = {"now": now, "first": first, "source": "public", "target": [round(x, 6) for x in shares],
                  "shares": [round(sum(n for s, n in scores.items() if s >= c) / total, 6) for c in now]}
    else:
        record = None
    update(key, cuts=record)
    return scores


def rescore(key, chosen, cuts=None, conditions=None):
    """Tier finished job `key` again with the user's weights {term: weight} ({}: its defaults), cut-offs (`cuts`;
    None: from the public SNPs) and conditions (None: all), on the pool like a scoring run, so its pages show progress
    meanwhile. False when the job already has these rules."""
    d = folder(key)
    previous, job, own = (d / "weights.yaml").read_bytes(), read(key), list(cuts) if cuts else None
    was = (job.get("cuts") or {}).get("now") if (job.get("cuts") or {}).get("source") == "own" else None
    if dict(first_rules(d)["weights"], **chosen) == (weights(d) or {}).get("weights") and own == was \
            and (list(conditions) if conditions else None) == custom_conditions(d):
        return False
    set_weights(d, chosen, own, conditions)
    (d / ".weights.previous").write_bytes(previous)
    update(key, state="queued", stage="queued", heartbeat=time.time(),
           cuts={"now": own, "source": "own"} if own else None, **({"cuts_before": job.get("cuts")} if job.get("cuts") else {}))
    submit(key, _retier)
    return True


def _retier(key):
    """rescore()'s run: drops what was made from the old tiers (designed panels, GWAS loci, chip comparisons), settles
    the cut-offs (tier_cuts), writes tiers.parquet and summary.json again and, for rules other than the first ones, the
    public background's tiers under them (public_tiers.json). On a failure the job goes back to its earlier rules and
    says so."""
    key = str(key)
    with _lock:
        _queued.discard(key)
        _running.add(key)
    d, t0 = folder(key), time.time()
    try:
        if update(key, state="running", stage="tiers", started=t0, heartbeat=t0) is None:
            return
        for cache in ("panels", "loci"):
            shutil.rmtree(d / cache, ignore_errors=True)
        chip = read_json(d / "chip.json")
        if chip.pop("results", None) is not None:
            _write_json(d / "chip.json", chip)
        (d / "public_tiers.json").unlink(missing_ok=True)
        try:
            scores = tier_cuts(key, d)
            n = precompute(d)
            if custom(d):
                public_tiers(d, scores)
            error = None
        except Exception as e:  # noqa: BLE001 - the earlier rules and tiers come back; the page says so
            log.error("rescore_failed job_ref=%s exception=%s", job_ref(key), type(e).__name__)
            os.replace(d / ".weights.previous", d / "weights.yaml")
            update(key, cuts=read(key).get("cuts_before"))
            n = precompute(d)
            try:
                if custom(d):
                    public_tiers(d)
            except Exception:  # noqa: BLE001 - the Overview then shows no public background for these rules
                log.error("public_tiers_failed job_ref=%s", job_ref(key))
            error = "Scoring with these weights failed, so the results keep their earlier weights."
        (d / ".weights.previous").unlink(missing_ok=True)
        update(key, state="done", stage="done", n_rows=n, weights_sha256=sha256(d / "weights.yaml"),
               weights_custom=custom_weights(d), conditions=custom_conditions(d), weights_error=error, cuts_before=None)
        log.info("job_rescored job_ref=%s n_rows=%s seconds=%.1f", job_ref(key), n, time.time() - t0)
    finally:
        with _lock:
            _running.discard(key)
        try:
            lock_down(d)
        except FileNotFoundError:
            pass


def public_tiers(d, scores=None):
    """public_tiers.json: the tier counts of the release's public background (its pool) under job folder d's own
    rules, from `scores` (public_scores, read again when None), so the Overview compares like with like; nothing
    without a pool."""
    scores = public_scores(d) if scores is None else scores
    if not scores:
        return
    t1, t2, t3 = weights(d)["tiers"]
    counts = {1: 0, 2: 0, 3: 0, 4: 0}
    for s, k in scores.items():
        counts[1 if s >= t1 else 2 if s >= t2 else 3 if s >= t3 else 4] += k
    n = sum(counts.values()) or 1
    _write_json(d / "public_tiers.json", {"weights_sha256": sha256(d / "weights.yaml"), "scores": {str(s): k for s, k in sorted(scores.items())},
                                          "tiers": {str(t): {"n": k, "share": round(k / n, 6)} for t, k in counts.items() if k}})


def ident(name):
    """Quote a column name for DuckDB SQL."""
    return '"' + str(name).replace('"', '""') + '"'


def check_rows(path, cap):
    """Raise InputError when the file has more than `cap` data lines. Counts lines on the decompressed stream in
    bounded reads, so a huge or gzip-bomb file stops at the cap instead of filling memory or disk."""
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    n = 0
    with (gzip.open if gz else open)(path, "rb") as f:
        for line in iter(lambda: f.readline(1 << 20), b""):
            if not line.startswith(b"#") and line.strip():
                n += 1
                if n > cap + 1:  # + 1 for a header line
                    raise InputError(f"This list has more than {cap:,} SNPs, the most the portal scores at once. "
                                     "Split it into smaller files, or run snpscore on your own computer (see 'Run it locally').")


def read_json(path):
    try:
        return json.loads(Path(path).read_text())
    except (FileNotFoundError, ValueError):
        return {}


def lock_down(d):
    """Folder 0700, files 0600: results are readable only by the server's user."""
    d.chmod(0o700)
    for p in d.iterdir():
        p.chmod(0o600)


def _version(package):
    try:
        from importlib.metadata import version
        return version(package)
    except Exception:  # noqa: BLE001 - not installed as a distribution
        return None


def create_from_rows(rows, label, preset="all", kind="from_rows", input_format="rows", synthetic=False, weights=None, cuts=None,
                     positions=None, conditions=None):
    """Make a job from rows of (chrom, pos, id, ref, alt), e.g. a gene or interval candidate list. Returns the key."""
    fd, tmp = tempfile.mkstemp(dir=results_dir(), prefix=".rows-", suffix=".tsv")
    try:
        with os.fdopen(fd, "w") as f:
            f.write("chrom\tpos\tid\tref\talt\n")
            for row in rows:
                f.write("\t".join("" if v is None else str(v).replace("\t", " ") for v in row) + "\n")
        return create(Path(tmp), ".tsv", kind, preset, label, input_format, synthetic, weights=weights, cuts=cuts,
                      positions=positions, conditions=conditions)
    finally:
        Path(tmp).unlink(missing_ok=True)


def parse_paste(text, limit):
    """Rows (chrom, pos, None, ref, alt) from pasted 'chrom pos [ref alt]' lines (spaces, tabs, commas or ':'), or
    (None, None, rs ID, None, None) from a line starting with an rs ID (snpscore places it through EVA release 9)."""
    rows = []
    for number, line in enumerate(text.splitlines(), 1):
        fields = [f for f in re.split(r"[\s,;:]+", line.strip()) if f]
        if not fields or fields[0].startswith("#") or fields[0].lower() in ("chrom", "chr", "chromosome", "#chrom"):
            continue
        rs = re.fullmatch(r"rs\d{1,12}", fields[0], re.I)
        if not rs and (len(fields) < 2 or not fields[1].isdecimal()):  # not isdigit(): it accepts '²', which int() refuses
            raise InputError(f"Line {number}: expected a chromosome and a whole-number position, e.g. '25 28996360 C T', "
                             "or an rs ID.")
        if len(rows) == limit:
            raise InputError(f"Paste at most {limit:,} lines, or upload the list as a file.")
        ref, alt = (fields[2:4] + [None, None])[:2]
        rows.append((None, None, fields[0], None, None) if rs else (fields[0], int(fields[1]), None, ref, alt))
    if not rows:
        raise InputError("Paste at least one line with a chromosome and a position, e.g. '25 28996360 C T'.")
    return rows


SV_TYPES = re.compile(r"(?i)^<?(DEL|DUP|INV|INS|CNV|BND|TRA|deletion|duplication|inversion|insertion|translocation)(?:[:_]\w+)*>?$")
SV_REGION = re.compile(r"^([\w.]+)\s*:\s*([\d.,]+)\s*(bp|kb|mb)?\s*(?:-|\.\.|–)\s*([\d.,]+)\s*(bp|kb|mb)?$", re.I)
UNITS = {"": 1, "bp": 1, "kb": 1_000, "mb": 1_000_000}


def parse_sv_paste(text, limit):
    """Rows (chrom, start, end, svtype, id), 1-based and inclusive, from pasted lines 'chrom:start-end [type] [id]'
    (commas and kb/Mb allowed: 26:14.5-15Mb) or 'chrom start end [type] [id]' (spaces, tabs or commas between)."""
    rows = []
    for number, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#") or line.split()[0].lower() in ("chrom", "chr", "chromosome", "#chrom"):
            continue
        first, *rest = line.split()
        m = SV_REGION.match(first)
        if m:
            chrom, a, ua, b, ub = m.groups()
            try:
                start = round(float(a.replace(",", "")) * UNITS[(ua or ub or "").lower()])
                end = round(float(b.replace(",", "")) * UNITS[(ub or ua or "").lower()])
            except ValueError:
                raise InputError(f"Line {number}: a position that is not a number.") from None
        else:
            fields = [f for f in re.split(r"[\s,;]+", line) if f]
            if len(fields) < 3 or not fields[1].isdecimal() or not fields[2].isdecimal():
                raise InputError(f"Line {number}: expected chrom:start-end or 'chrom start end', e.g. 25:28,996,001-28,997,000 DEL "
                                 "or 25 28996001 28997000 DEL.")
            chrom, start, end, rest = fields[0], int(fields[1]), int(fields[2]), fields[3:]
        if start < 1 or end < start:
            raise InputError(f"Line {number}: the end must be at or after the start, and the start at least 1.")
        if len(rows) == limit:
            raise InputError(f"Paste at most {limit:,} lines, or upload the list as a file.")
        kind = next((t for t in rest if SV_TYPES.match(t)), None)
        name = next((t for t in rest if t != kind), None)
        rows.append((chrom, start, end, kind, name))
    if not rows:
        raise InputError("Paste at least one region, e.g. '25:28,996,001-28,997,000 DEL'.")
    return rows


def create_from_sv_rows(rows, label, preset="all", input_format="paste", weights=None, cuts=None, conditions=None):
    """Make an SV job from rows of (chrom, start, end, svtype, id), 1-based and inclusive. Returns the key."""
    fd, tmp = tempfile.mkstemp(dir=results_dir(), prefix=".rows-", suffix=".tsv")
    try:
        with os.fdopen(fd, "w") as f:
            f.write("chrom\tstart\tend\tsvtype\tid\n")
            for row in rows:
                f.write("\t".join("" if v is None else str(v).replace("\t", " ") for v in row) + "\n")
        return create(Path(tmp), ".tsv", "sv", preset, label, input_format, weights=weights, cuts=cuts, conditions=conditions)
    finally:
        Path(tmp).unlink(missing_ok=True)


# ---- lifecycle ----

def delete(key):
    """Delete a job now (the 'Delete now' button). A running job's folder is DuckDB's spill folder, so it only loses
    job.json (its pages say deleted, and it stops at its next stage); run() removes the folder when it ends."""
    key = str(key)
    with _lock:
        _queued.discard(key)
        running = key in _running
        if running:
            _deleted.add(key)
    if running:
        (folder(key) / "job.json").unlink(missing_ok=True)
    else:
        shutil.rmtree(folder(key), ignore_errors=True)
    log.info("job_deleted_by_user job_ref=%s", job_ref(key))


def cleanup():
    """Delete job folders whose job.json is older than SNPPORTAL_KEEP_HOURS (default 24), Design panel folders whose
    'created' marker is, and stray upload files; nothing on a local install. Safe to run concurrently: anything already
    gone is skipped. Returns the number of entries removed."""
    if keep_seconds() is None:
        return 0
    cutoff = time.time() - keep_seconds()
    removed = 0
    for p in results_dir().iterdir():
        try:
            mark = next((p / m for m in ("created", "job.json") if (p / m).exists()), p)  # a panel's age: from its start
            age = mark.stat().st_mtime
            if age >= cutoff:
                continue
            if p.is_dir():
                shutil.rmtree(p, ignore_errors=True)
            else:
                p.unlink()
            removed += 1
        except FileNotFoundError:
            continue
    if removed:
        log.info("cleanup removed=%d", removed)
    return removed


def provenance(job, trait=None, filters=None):
    """'#' header lines for exports and figure captions: release, hashes, preset, filters, PROVISIONAL rules,
    SYNTHETIC inputs and the equivalent snpscore command. Never includes SNPs or file names."""
    trait = trait or job.get("preset") or "all"
    lines = [
        f"salmobase functional SNP portal, exported {utc()}",
        f"release {job.get('release')} ({job.get('assembly', 'Ssal_v3.1')}); manifest sha256 {job.get('manifest_sha256')}; "
        f"weights sha256 {job.get('weights_sha256')}",
        f"snpscore {job.get('snpscore_version')}; duckdb {job.get('duckdb_version')}; job created {job.get('created_utc')}",
        f"conditions {conditions_text(job['conditions']) if job.get('conditions') else trait_label(trait)}; "
        f"filters: {', '.join(f'{k}={v}' for k, v in (filters or {}).items()) or 'none'}",
        "tier rules PROVISIONAL (prototype weights, under review)",
    ]
    custom = job.get("weights_custom") or {}
    if custom or job.get("cuts"):  # the user's own weights and score bands (G, 2026-11-27)
        lines.insert(-1, ("your own weights: " + weights_text(custom) + "; " if custom else "") + cuts_text(job))
    if job.get("synthetic_input") or job.get("synthetic_layers"):
        lines.append("SYNTHETIC: built from synthetic test data, not real results")
    cli = cli_trait(trait)
    sv = job.get("input_kind") == "sv"
    if sv:
        lines.insert(-1, "structural variants: each scored by the evidence it overlaps (snpscore sv), the weights as for SNPs")
    lines.append(f"equivalent command: snpscore {'sv' if sv else 'annotate'} <your list> --release <release {job.get('release')}> --trait "
                 + ("all, with the job's weights.yaml (its own list of conditions)" if job.get("conditions") else
                    cli or f"all (the portal scored tiers for {trait_label(trait)}, which snpscore has no name for)"))
    return ["# " + line for line in lines]
