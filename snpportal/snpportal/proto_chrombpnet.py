"""PROTOTYPE (2026-12-11, for G to review; not for merging as is): the ChromBPNet models' base contributions (the
contribution bigWigs on salmobase) in the Locus browser, either joined with the precomputed SNP effects (the release's
`chrombpnet` layer) in one group (`?proto=1`), or as a group of their own under the effects group as it is (`?proto=2`).
A combined row (the contributions stacked by tissue, as the ATAC-seq combined track; in the joined group, at each SNP
the strongest model's effect), and opened, one row per model in its tissue colour. The area is how much each reference
base adds to (up) or takes from (down) the predicted accessibility; a dot is what the SNP's alt allele is predicted to
do, up red (more accessible) or down blue (less), on its own scale. Zoomed in to CONTRIB_BASES or less, the area becomes
the reference letters, each as tall as its contribution. A model has values only near its peaks (the 2,114 bp around
each peak summit that it was explained on): there the no-change line takes the row's colour, elsewhere it is grey."""
from __future__ import annotations

import concurrent.futures
import struct
from html import escape

from snpscore import bbi

from . import jobs, locus, locus_svg, palette, results
from .browser import G, TEXT, W, group, model_tissue, row, separated, trk, TISSUE_NAMES
from .lib import locus as sl
from .lib import predict as lp

CONTRIB_BASES = 300  # windows up to this wide draw each reference base as a letter at its contribution
EFFECT_AXIS = 2.0  # |log2 FC| at a dot's full reach, square-root scaled: the 0.5 the tiers count sits at half height
TISSUE_STACK = ("Brain", "Gonad", "Liver", "Muscle", "Gill", "HeadKidney", "Embryo")  # the combined row's stack, bottom up
SMOOTH = 10  # bases: contributions are averaged over this many bases first, so that a motif reads as one bump
PER_BASE_READ = 20_000  # drawn views up to this wide are read base by base (and smoothed); wider ones from zoom levels
NO_VALUES = "grey line: no values (away from the model's peaks)"


def contrib_urls():
    """{model name: its contribution bigWig} (lib/models.yaml: the model release's tracks/ folder)."""
    return {m["name"]: f"{m['url']}tracks/{m['name']}.contrib_counts.bw" for m in lp.models(jobs.release_info()["assembly"])}


def envelope(url, chrom, start, end, n):
    """[(highest, lowest, measured)] in each of n bins across start-end of the contributions averaged over SMOOTH
    bases: read base by base in views up to PER_BASE_READ, else from the coarsest zoom level whose records fit a bin
    (their means, 16 bp or more). The highest and lowest of each bin, as IGV's max/min windowing, so that a bump keeps
    its height at any zoom; measured: whether the model has any value in the bin."""
    f = bbi.open_bbi(url)
    width = (end - start) / n
    hi, lo, cov = [0.0] * n, [0.0] * n, [False] * n
    records = []
    if end - start <= PER_BASE_READ:
        vals, have = [0.0] * (end - start), [False] * (end - start)
        for a, e, v in f.values(chrom, start, end):
            for p in range(max(a, start), min(e, end)):
                vals[p - start], have[p - start] = v, True
        cum, half = [0.0], SMOOTH // 2
        for v in vals:
            cum.append(cum[-1] + v)
        for i in range(len(vals)):
            if have[i]:
                a, e = max(0, i - half), min(len(vals), i - half + SMOOTH)
                records.append((start + i, start + i + 1, (cum[e] - cum[a]) / SMOOTH))
    else:
        zooms = [z for z in f.zooms if z[0] <= width] or f.zooms[:1]
        for chrom_id, data in f._data(max(zooms)[2], chrom, start, end):
            for pos in range(0, len(data), 32):
                cid, a, e, count, _, _, total, _ = struct.unpack_from("<IIIIffff", data, pos)
                if cid == chrom_id and count and a < end and e > start:
                    records.append((a, e, total / count))
    for a, e, v in records:
        for k in range(max(0, int((a - start) / width)), min(n - 1, int((e - 1 - start) / width)) + 1):
            hi[k], lo[k], cov[k] = max(hi[k], v), min(lo[k], v), True
    return list(zip(hi, lo, cov))


def read_envelopes(s, ax, urls, deadline):
    """(xs, {name: [(highest, lowest, measured)] per bin}): about one bin per 1.5 px across the drawn view."""
    n = max(50, int((ax.x(s["end"]) - ax.x(s["start"])) / 1.5))
    names = list(urls)
    with concurrent.futures.ThreadPoolExecutor(8) as ex:
        futures = [ex.submit(envelope, urls[k], s["chrom"], s["start"], s["end"], n) for k in names]
        concurrent.futures.wait(futures, timeout=deadline)
        got = [f.result() if f.done() and f.exception() is None else None for f in futures]
    step = (s["end"] - s["start"]) / n
    xs = [ax.x(s["start"] + (i + 0.5) * step) for i in range(n)]
    return xs, {k: v for k, v in zip(names, got) if v is not None}


def read_contribs(s, urls):
    """{name: [value or None per base]} across the drawn view (None where the model has no value)."""
    def one(url):
        vals = [None] * (s["end"] - s["start"])
        for a, e, v in bbi.open_bbi(url).values(s["chrom"], s["start"], s["end"]):
            for p in range(max(a, s["start"]), min(e, s["end"])):
                vals[p - s["start"]] = v
        return vals
    names = list(urls)
    with concurrent.futures.ThreadPoolExecutor(8) as ex:
        futures = [ex.submit(one, urls[n]) for n in names]
        got = [f.result() if f.exception() is None else None for f in futures]
    return {n: v for n, v in zip(names, got) if v is not None}


def runs(cov):
    """[(first, last)] of the index runs where cov is true."""
    out, first = [], None
    for i, c in enumerate(list(cov) + [False]):
        if c and first is None:
            first = i
        elif not c and first is not None:
            out.append((first, i - 1))
            first = None
    return out


def measured(xs, cov, mid, colour, width=1.0):
    """The no-change line in `colour` where there are values, over the grey one (baseline) drawn everywhere, so that
    a grey line means no values, not a contribution of 0."""
    half = (xs[1] - xs[0]) / 2 if len(xs) > 1 else 1
    return "".join(f'<line x1="{xs[a] - half:.1f}" x2="{xs[b] + half:.1f}" y1="{mid}" y2="{mid}" stroke="{colour}" '
                   f'stroke-width="{width}"/>' for a, b in runs(cov))


def envelope_area(xs, env, mid, reach, scale, fill, opacity):
    """The envelope as shapes, one per measured stretch: its highest values up from the line, its lowest down."""
    out = []
    for a, b in runs([c for _, _, c in env]):
        sx, seg = xs[a:b + 1], env[a:b + 1]
        up = [mid - reach * min(1, h / scale) for h, _, _ in seg]
        down = [mid - reach * max(-1, lo / scale) for _, lo, _ in seg]
        pts = " ".join(f"{x:.1f},{y:.1f}" for x, y in zip(sx, up)) + " " + " ".join(
            f"{x:.1f},{y:.1f}" for x, y in zip(reversed(sx), reversed(down)))
        out.append(f'<polygon points="{pts}" fill="{fill}" fill-opacity="{opacity}" stroke="{fill}" stroke-width="0.5"/>')
    return "".join(out)


def letters(s, ax, values, mid, reach, scale, title=""):
    """The reference bases as letters as tall as their contribution: up where it raises the prediction, down (hanging
    from the line) where it lowers it; none where there is no value."""
    seq = locus.reference(s["chrom"], s["start"], s["end"])
    cw = ax.x(s["start"] + 1) - ax.x(s["start"])
    out = []
    for i, (b, v) in enumerate(zip(seq, values)):
        if v is None:
            continue
        h = reach * min(1, abs(v) / scale)
        if b not in palette.BASES or h < 0.6:
            continue
        x = ax.x(s["start"] + i)
        bottom = mid if v > 0 else mid + h
        tip = f"{b} at {s['chrom']}:{s['start'] + i + 1:,}: {v:+.3f}{title}"
        out.append(f'<g><title>{escape(tip)}</title>{locus_svg._letter(b, x + 0.06 * cw, bottom, 0.88 * cw, h)}</g>')
    return "".join(out)


def dot_y(effect, mid, reach):
    return mid - (1 if effect > 0 else -1) * reach * min(1, (abs(effect) / EFFECT_AXIS) ** 0.5)


def effect_dot(ax, layer, site, mid, reach, before="", after="", base_level=False):
    """A lollipop at the SNP: its stem from the line, its dot at the effect (red up, blue down). Where p >= 0.01 a
    small pale dot without a stem, so that the effects that pass stand out; hollow outside the model's own training
    peaks. At base level the alt allele's letter beside the dot."""
    pos, ref, alt, score, p, effect, pvalue, in_peak = site
    if effect is None:
        return ""
    x, y = ax.x(pos - 0.5), dot_y(effect, mid, reach)
    down = effect < 0
    colour = palette.EFFECTS["down" if down else "up"]
    pale, hollow = pvalue is not None and pvalue >= 0.01, in_peak is False
    pct = abs(100 * (2 ** effect - 1))
    tip = (f"{layer['label']}: {ref}>{alt} at {pos:,}, the alt allele predicted {layer['down'] if down else layer['up']}, "
           f"{pct:.0f}% {'less' if down else 'more'} signal (log2 FC {effect:+.2f})")
    if pvalue is not None:
        tip += f"; p = {results.p_text(pvalue)}" + ("" if pale else " (p < 0.01)")
    if hollow:
        tip += "; outside the model's own training peaks"
    if pale:
        r, op, stem = 1.7, ' opacity="0.45"', ""
    else:
        r, op = 2.8, ""
        stem = f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{mid}" y2="{y:.1f}" stroke="{colour}" stroke-width="1"/>'
    fill = "#FFFFFF" if hollow else colour
    label = ""
    if base_level and alt in palette.BASES:
        label = locus_svg._t(x, y - 5 if not down else y + 12, alt, 10, palette.BASES[alt], "middle", "700")
    return (f'<g{op}><title>{escape(before + tip + after)}</title>{stem}'
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}" stroke="{colour if hollow else "#FFFFFF"}" '
            f'stroke-width="{1.1 if hollow else 0.8}"/>{label}</g>')


def snp_bands(ax, sites, h):
    """At base level, a faint band behind each scored SNP's column."""
    out, seen = [], set()
    for site in sites:
        if site[0] in seen:
            continue
        seen.add(site[0])
        x0, x1 = ax.x(site[0] - 1), ax.x(site[0])
        out.append(f'<rect x="{x0:.1f}" y="0" width="{x1 - x0:.1f}" height="{h}" fill="{G[200]}" fill-opacity="0.7"/>')
    return "".join(out)


def guides(mid, reach):
    """Faint dashed lines at |log2 FC| 0.5 each way: a dot beyond them counts in the tiers."""
    d = reach * (0.5 / EFFECT_AXIS) ** 0.5
    return "".join(f'<line x1="{-W}" x2="{2 * W}" y1="{mid + k * d:.1f}" y2="{mid + k * d:.1f}" stroke="{G[300]}" '
                   f'stroke-width="0.6" stroke-dasharray="2 3"/>' for k in (-1, 1))


def baseline(mid):
    """The grey no-change line across the whole row: what shows where there are no values."""
    return f'<line x1="{-W}" x2="{2 * W}" y1="{mid}" y2="{mid}" stroke="{G[300]}" stroke-width="0.8"/>'


def chrombpnet_group(s, ax, data, open_, deadline=20.0, effects=True, autoscale=True):
    """The prototype group (module doc): with `effects`, contributions and SNP effects joined ('scores', in the place of
    the effects group); without, the contributions alone ('contrib', under the effects group). None without the set."""
    models = [m for m in (data.get("scores") or {}).items() if m[1].get("group")]
    urls = {k: u for k, u in contrib_urls().items() if k in dict(models)}
    if not models:
        return None
    shown = s.get("shown") or (s["start"], s["end"])
    wide = shown[1] - shown[0] > sl.MAX_SIGNAL
    per_base = shown[1] - shown[0] <= CONTRIB_BASES
    tissue = {k: model_tissue(layer) for k, layer in models}
    contrib = {}
    if wide:
        xs, env = [], {}
    elif per_base:
        contrib = read_contribs(s, urls)
        xs = [ax.x(s["start"] + i + 0.5) for i in range(s["end"] - s["start"])]
        env = {k: [(max(0, v), min(0, v), True) if v is not None else (0.0, 0.0, False) for v in vs]
               for k, vs in contrib.items()}
    else:
        xs, env = read_envelopes(s, ax, urls, deadline)
    inside = [i for i, x in enumerate(xs) if 0 <= x <= W]  # the scales come from the window, not its margin

    def top(vals):
        return max([max(vals[i][0], -vals[i][1]) for i in inside] + [1e-9])
    scales = {k: top(v) for k, v in env.items()}
    shared = max(scales.values(), default=1e-9)
    stacks = {}  # each tissue the mean of its models that have values in the bin
    for t in TISSUE_STACK:
        vs = [env[k] for k, _ in models if tissue[k] == t and k in env]
        if vs:
            stack = []
            for i in range(len(xs)):
                got = [v[i] for v in vs if v[i][2]]
                stack.append((sum(g[0] for g in got) / len(got), sum(g[1] for g in got) / len(got)) if got else (0.0, 0.0))
            stacks[t] = stack
    smax = max([max(sum(stacks[t][i][0] for t in stacks), -sum(stacks[t][i][1] for t in stacks)) for i in inside] + [1e-9])
    anywhere = [any(env[k][i][2] for k in env) for i in range(len(xs))]

    # the combined row
    mid, reach = (34, 30) if effects else (28, 25)
    body = ([snp_bands(ax, [x for _, layer in models for x in layer["sites"]], 2 * mid)] if per_base else []) + \
        [baseline(mid), measured(xs, anywhere, mid, G[700]) if xs else ""] + ([guides(mid, reach)] if effects else [])
    if per_base and contrib:
        net = []
        for i in range(len(xs)):
            parts = []
            for t in TISSUE_STACK:
                got = [contrib[k][i] for k, _ in models if tissue[k] == t and k in contrib and contrib[k][i] is not None]
                if got:
                    parts.append(sum(got) / len(got))
            net.append(sum(parts) if parts else None)
        body.append(letters(s, ax, net, mid, reach, max([abs(net[i]) for i in inside if net[i] is not None] + [1e-9]),
                            " (each tissue's mean, summed)"))
    else:
        for part in (0, 1):  # the highest values stacked up, the lowest down
            base = [0.0] * len(xs)
            for t in stacks:
                topv = [b + stacks[t][i][part] for i, b in enumerate(base)]
                ys_top = [mid - reach * max(-1, min(1, x / smax)) for x in topv]
                ys_base = [mid - reach * max(-1, min(1, x / smax)) for x in base]
                pts = " ".join(f"{x:.1f},{y:.1f}" for x, y in zip(xs, ys_top)) + " " + " ".join(
                    f"{x:.1f},{y:.1f}" for x, y in zip(reversed(xs), reversed(ys_base)))
                n = sum(1 for k, _ in models if tissue[k] == t)
                body.append(f'<g><title>{TISSUE_NAMES.get(t, t)}: the base contributions of its {n} model{"s" if n > 1 else ""}'
                            f' (their mean)</title><polygon points="{pts}" fill="{palette.TISSUES.get(t, G[700])}" '
                            f'fill-opacity="0.7"/></g>')
                base = topv
    if effects:
        at = {}
        for k, layer in models:
            for site in layer["sites"]:
                at.setdefault(site[:3], []).append({"layer": layer, "site": site, "score": site[3], "effect": site[5],
                                                    "pvalue": site[6], "short": layer["short"], "tissue": tissue[k]})
        dots = []
        for _, scores in sorted(at.items()):
            best, sig = results.strongest(scores), [x for x in scores if results.significant(x)]
            if best is None:
                continue
            before = f"The strongest of {len(scores)} models{' with p < 0.01' if results.significant(best) else ''}: "
            after = (f"; p < 0.01 in {len(sig)} of {len(scores)} models") if sig else "; no model p < 0.01"
            dots.append(effect_dot(ax, best["layer"], best["site"], mid, reach, before, after, base_level=per_base))
        body += sorted(dots, key=lambda d: ' opacity="0.45"' not in d)  # the pale ones under the others
    if wide:
        body.append(locus_svg._t(4, 11, f"contributions: zoom in to {sl.MAX_SIGNAL // 1000} kb or less", TEXT, G[700]))
    rows = [row("Combined", trk(2 * mid, "".join(body)), "by tissue" + (" · strongest model" if effects else ""),
                title="The base contributions of the 14 models stacked by tissue (each tissue the mean of its models), as "
                      "the ATAC-seq combined track" + ("; at each SNP the strongest model's predicted effect" if effects else ""))]

    # a row per model
    mid, reach = (22, 19) if effects else (18, 16)
    more = []
    for k, layer in models:
        colour = palette.TISSUES.get(tissue[k], G[700])
        parts = ([snp_bands(ax, layer["sites"], 2 * mid)] if per_base else []) + [baseline(mid)]
        scale = max(scales.get(k, 1e-9), shared / 4) if autoscale else shared  # its own, at most 4x the shared
        if k in env:
            parts.append(measured(xs, [c for _, _, c in env[k]], mid, colour))
            if per_base:
                parts.append(letters(s, ax, contrib[k], mid, reach, scale, f" in {layer['short']}"))
            else:
                parts.append(f'<g><title>{escape(layer["label"])}: how much each base adds to (up) or takes from (down) '
                             f'the predicted accessibility</title>{envelope_area(xs, env[k], mid, reach, scale, colour, 0.6)}</g>')
        if effects:
            dots = [effect_dot(ax, layer, site, mid, reach, base_level=per_base) for site in layer["sites"]]
            parts += sorted(dots, key=lambda d: ' opacity="0.45"' not in d)
        r = row(layer["short"], trk(2 * mid, "".join(parts)), tissue=model_tissue(layer),
                title=f"{layer['label']}: base contributions" + (" (area) and its predicted SNP effects (dots)" if effects else ""))
        r["kin"] = layer.get("group")
        more.append(r)
    more = separated(more, "kin")
    what = ("letters: each reference base as tall as its contribution" if per_base
            else "area: what each base adds to (up) or takes from (down) the predicted accessibility")
    if not effects:
        return group("contrib", "Base contributions: ChromBPNet", f"{what} · {NO_VALUES}", rows, more=more,
                     more_label=f"{len(more)} models", open_=open_,
                     about="ChromBPNet base contributions (DeepSHAP, the counts head; salmobase tracks/)")
    legend = [("sp-effect-up", "alt allele more accessible"), ("sp-effect-down", "less accessible"),
              ("sp-effect-up sp-effect-pale", "small and pale: p ≥ 0.01"), ("sp-effect-hollow", "hollow: outside the model's peaks")]
    note = f"{what} · dots: the alt allele's predicted change · dashed: ±0.5 log2, counted in the tiers · {NO_VALUES}"
    return group("scores", "ChromBPNet predictions", note, rows, more=more, more_label=f"{len(more)} models", open_=open_,
                 legend=legend, about="ChromBPNet: base contributions (DeepSHAP, the counts head; salmobase tracks/) and "
                 "the precomputed effects of the public SNPs (the release's chrombpnet layer)")
