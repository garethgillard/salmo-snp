"""Figures: pure functions from plain data to SVG strings, for pages and downloads.

Conventions every figure follows:
- svg() wraps the body: role="img" with <title> and <desc>; the provenance caption goes in <desc> for downloads.
- Colours are literal hex values from palette.py, never var(--...), so saved SVG and PNG files keep their colours.
- Every label goes through html.escape. Tooltips are SVG <title> elements.
- Marks link to the results table when given a link (an href string, or a function returning one); downloads
  leave links out.
- Figures built from synthetic data say so in their <desc> (the results title says it on screen).
- No Django imports, so this module can move into snpscore later.
"""
from __future__ import annotations

import contextvars
import math
from functools import lru_cache
from html import escape

from . import palette

FONT = "system-ui, -apple-system, 'Segoe UI', Roboto, Arial, sans-serif"
_cuts = contextvars.ContextVar("snpportal_cuts", default=None)  # the cut-offs of the job whose page this is (use_cuts)


@lru_cache(maxsize=1)
def default_cuts():
    """The installed weights.yaml's score cut-offs between the bands (5, 3, 1)."""
    import snpscore
    return tuple((snpscore.load_weights() or {}).get("tiers") or (5, 3, 1))


def cuts():
    """The score cut-offs between the bands: those of the job whose page this is (its weights.yaml's: the user's own,
    or set from the public SNPs; jobs.middleware), else the installed weights.yaml's."""
    return _cuts.get() or default_cuts()


def use_cuts(c):
    """Make `c` (a job's cut-offs; None: the installed ones) this request's cut-offs; returns the token to reset."""
    return _cuts.set(tuple(int(x) for x in c) if c else None)


def bands(c=None):
    """{tier: its score band}, '5+', '3–4', '1–2', '0' for cut-offs 5, 3, 1 (G, 2026-11-27: the pages show a score in
    its band's colour, never a tier number; the data keep the tier). `c`: a job's cut-offs, else weights.yaml's."""
    c, out, top = list(c or cuts()), {}, None
    for i, x in enumerate(c):
        out[i + 1] = f"{x}+" if top is None else f"{x}–{top - 1}" if top - 1 > x else f"{x}"
        top = x
    out[len(c) + 1] = "0" if c[-1] == 1 else f"0–{c[-1] - 1}"
    return out


def tier_name(t):
    """A legend's name of tier t's band: 'score 5+', ..., 'score 0 (no evidence)'."""
    b = bands()[t]
    return f"score {b}" + (" (no evidence)" if b == "0" else "")


STAGE_LABELS = {"LateBlastulation": "Blastula", "MidGastrulation": "Gastrula", "EarlySomitogenesis": "E somit.",  # the one
                "MidSomitogenesis": "M somit.", "LateSomitogenesis": "L somit."}  # short name of each embryo stage
TISSUE_NAMES = {"HeadKidney": "Head kidney"}  # tissue keys of the condition names, as pages write them
TREATMENTS = {"pbs": "PBS", "polyIC": "poly I:C", "vibrio": "Vibrio"}  # the ImmunoMap's head kidney conditions


def condition_label(condition):
    """(tissue, short label): ('Brain', 'Imm F') for Brain_Immature_Female, ('HeadKidney', 'poly I:C') for the
    ImmunoMap's HeadKidney_invivo_polyIC, ('Embryo', 'Blastula') for LateBlastulation."""
    parts = condition.split("_")
    if len(parts) == 3 and parts[1] in ("invivo", "invitro"):
        return parts[0], TREATMENTS.get(parts[2], parts[2]) + (" in vitro" if parts[1] == "invitro" else "")
    if len(parts) == 3:
        return parts[0], f"{parts[1][:3]} {parts[2][0]}"
    return "Embryo", STAGE_LABELS.get(condition, condition)


def tissue_name(tissue):
    return TISSUE_NAMES.get(tissue, tissue)
IDEOGRAM_TIER4 = palette.GREY[300]  # #F0F0F0 would vanish on the white chromosome
IDEOGRAM_OTHER = palette.GREY[300]  # bins whose SNPs are all in tier 3-4


def svg(width, height, title, desc, body, synthetic=False):
    """A complete standalone SVG document. A synthetic figure says so in its <desc>, which downloads keep; on screen
    only the results title says it."""
    if synthetic:
        desc = f"{desc} SYNTHETIC test data: not real results.".strip()
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" '
            f'role="img" font-family="{escape(FONT)}" font-size="12" fill="{palette.GREY[900]}">'
            f'<title>{escape(title)}</title><desc>{escape(desc)}</desc>{body}</svg>')


def share_label(n, total):
    """n of total as a whole percentage for labels: '<1%' rather than '0%' for a few, so a small count never reads as
    none, and '>99%' rather than '100%' for all but a few, so the shares never add up to more than 100%."""
    x = 100 * n / total if total else 0
    return "0%" if not n else "<1%" if x < 1 else ">99%" if x > 99 and n < total else f"{x:.0f}%"


def _a(href, inner):
    return f'<a href="{escape(href)}">{inner}</a>' if href else inner


def _rect(x, y, w, h, fill, tip=None, href=None, extra=""):
    tip = f"<title>{escape(tip)}</title>" if tip else ""
    return _a(href, f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(w, 0):.1f}" height="{h:.1f}" fill="{fill}"{extra}>{tip}</rect>')


def _text(x, y, text, anchor="start", **attrs):
    extra = "".join(f' {k.replace("_", "-")}="{v}"' for k, v in attrs.items())
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}"{extra}>{escape(str(text))}</text>'


def _legend(items, x, y):
    """Swatches with labels in one row: items [(fill, label)]."""
    out = []
    for fill, label in items:
        out.append(f'<rect x="{x}" y="{y}" width="11" height="11" fill="{fill}" stroke="{palette.GREY[500]}"/>'
                   + _text(x + 16, y + 9.5, label, font_size=11))
        x += 30 + 6.2 * len(label)
    return "".join(out)


def _tier_fill(tier):
    return palette.TIERS.get(int(tier), palette.TIERS[4])


def mix(a, b, t):
    """The colour t (0-1) of the way from palette colour a to b, for sequential scales."""
    t = min(max(t, 0.0), 1.0)
    return "#" + "".join(f"{round(int(a[i:i + 2], 16) * (1 - t) + int(b[i:i + 2], 16) * t):02X}" for i in (1, 3, 5))


def _row_legend(items, y, width, size=12, step=24, stroke=None):
    """Swatches with labels in one row, wrapping onto another only when the row is full (G, 2026-11-28: legends on one
    line): items [(fill, label, href)]. Returns (svg, the y under the last row)."""
    out, x = [], 0.0
    for fill, label, href in items:
        w = 18 + size * 0.56 * len(label) + 18
        if x and x + w - 18 > width:
            x, y = 0.0, y + step
        out.append(_a(href, f'<rect x="{x:.0f}" y="{y}" width="12" height="12" fill="{fill}" stroke="{stroke or palette.GREY[500]}"/>'
                            + _text(x + 18, y + 10.5, label, font_size=size, **{"class": "sp-lg"})))
        x += w
    return "".join(out), y + 12


def bar(parts, title, desc="", synthetic=False, marks=None, outline=False):
    """One horizontal bar split into parts [(label, n, fill, href)], with a legend of counts and shares in one row;
    marks: short text printed inside each wide enough part (e.g. the tier number); outline: a dark rim on its boxes (the
    assay check's, as the Overview's: its pass part is white). Text has class sp-lg, which portal.css enlarges on
    phones, where the 640-wide figure is drawn at about half size."""
    total = sum(n for _, n, _, _ in parts) or 1
    width, x, body = 640, 0.0, []
    edge = f' stroke="{palette.GREY[900]}" stroke-width="0.75"' if outline else None
    for i, (name, n, fill, href) in enumerate(parts):
        w = width * n / total
        body.append(_rect(x, 0, w, 28, fill, f"{name}: {n:,} ({share_label(n, total)})", href,
                          edge or f' stroke="{palette.edge(fill) or palette.WHITE}"'))  # white: outlined
        if marks and w > 24:
            body.append(_text(x + w / 2, 18.5, marks[i], "middle", fill=palette.text_on(fill), font_weight=600,
                              pointer_events="none", **{"class": "sp-lg"}))
        x += w
    legend, bottom = _row_legend([(fill, f"{name}: {n:,} ({share_label(n, total)})", href) for name, n, fill, href in parts],
                                 40, width, 14, 24, palette.GREY[900] if outline else None)
    return svg(width, bottom + 4, title, desc, "".join(body) + legend, synthetic)


def summary(head, groups, title, desc="", synthetic=False, width=580, row=False, columns=False):
    """The Overview's summary, drawn to sit beside the ideogram: key numbers, then one stacked bar per way of grouping
    the SNPs, with its title and note above and a two-column legend of counts and shares below. head: [(number,
    label, note, href)], a note's lines split by '\\n'; groups: [{title, note, parts: [(name, n, fill, href)],
    background: [(name, share, fill)] or None, outline: a dark rim on its boxes}]. A background is a thin bar under the SNPs' bar: the same split for
    public sites. Parts with an href link to the table filtered to them. Labels and legends have class sp-ph, which
    portal.css enlarges on phones (the figure is drawn at about half size there), so lines are spaced for that; the
    notes beside the titles (class sp-fnote) are left out there. row: each legend in one row (the Design panel's At a
    glance), not two columns. columns: the key numbers and the groups side by side in one short, wide box (a GWAS
    job's summary above its Manhattan plot, G 2026-11-29: draw it at the page's width; summary_columns)."""
    if columns:
        return summary_columns(head, groups, title, desc, synthetic, width)
    out, col, line = [], width / max(len(head), 1), 22  # a line holds a phone's enlarged text
    ph = {"class": "sp-ph"}
    bottom = 0
    for i, (number, label, note, href) in enumerate(head):
        x = i * col
        out.append(_a(href, _text(x, 28, number, font_size=28, font_weight=600) + _text(x, 50, label, font_size=13, **ph)))
        for k, text in enumerate((note or "").split("\n") if note else ()):
            out.append(_text(x, 50 + line * (k + 1), text, font_size=12, fill=palette.GREY[700], **ph))
            bottom = max(bottom, k + 1)
    y = 50 + line * bottom + 34 if head else 16  # no key numbers: the bars start at the top
    for g in groups:
        total = sum(n for _, n, _, _ in g["parts"]) or 1
        out.append(_text(0, y, g["title"], font_size=13, font_weight=600, **ph)
                   + _text(width, y, g["note"], "end", font_size=12, fill=palette.GREY[700], **{"class": "sp-fnote"}))
        x, y = 0.0, y + 8
        edge = f' stroke="{palette.GREY[900]}" stroke-width="0.75"' if g.get("outline") else None  # boxes with a dark rim
        for name, n, fill, href in g["parts"]:
            w = width * n / total
            out.append(_rect(x, y, w, 26, fill, f"{g['title']}: {name}, {n:,} SNP{'' if n == 1 else 's'} ({share_label(n, total)})",
                             href, edge or f' stroke="{palette.edge(fill) or palette.WHITE}"'))
            if w > 11.5 * len(f"{n:,}") + 8:  # room for the number at a phone's size too
                out.append(_text(x + w / 2, y + 17.5, f"{n:,}", "middle", fill=palette.text_on(fill), font_weight=600,
                                 pointer_events="none", **ph))
            x += w
        y += 26
        if g.get("background"):
            x = 0.0
            for name, share, fill in g["background"]:
                out.append(_rect(x, y + 3, width * share, 6, fill, f"Public sites: {name}, {share_label(share, 1)}",
                                 extra=f' stroke="{palette.WHITE}" stroke-width="0.5"'))
                x += width * share
            y += 9
        if row:
            legend, bottom = _row_legend([(fill, f"{name}: {n:,} ({share_label(n, total)})", href) for name, n, fill, href in g["parts"]],
                                         y + 12, width, 12, line, palette.GREY[900] if g.get("outline") else None)
            out.append(legend)
            y = bottom + 30
            continue
        for i, (name, n, fill, href) in enumerate(g["parts"]):
            lx, ly = (i % 2) * width / 2, y + 12 + (i // 2) * line
            out.append(_a(href, f'<rect x="{lx:.0f}" y="{ly}" width="12" height="12" fill="{fill}" '
                                f'stroke="{palette.GREY[900 if g.get("outline") else 500]}"/>'
                                + _text(lx + 18, ly + 10.5, f"{name}: {n:,} ({share_label(n, total)})", font_size=12, **ph)))
        y += 12 + (len(g["parts"]) + 1) // 2 * line + 26
    return svg(width, y - 22, title, desc, "".join(out), synthetic)


def summary_columns(head, groups, title, desc="", synthetic=False, width=1200):
    """summary() in one row: the key numbers in a narrow first column, then each group in a column of its own (its
    title, its note under it, its stacked bar over the public sites' and its legend in two columns, the second as far right as the first's
    longest item needs, or one when they do not fit), so the whole is about 130 px high at a page's width."""
    out, gap, line = [], 32, 20
    first = 120 if head else 0
    col = (width - first - gap * max(len(groups) - (0 if head else 1), 0)) / max(len(groups), 1)
    bottom = 0
    for i, (number, label, note, href) in enumerate(head):
        y = 30 + i * 70
        out.append(_a(href, _text(0, y, number, font_size=28, font_weight=600) + _text(0, y + 20, label, font_size=13)))
        for k, text in enumerate((note or "").split("\n") if note else ()):
            out.append(_text(0, y + 20 + 16 * (k + 1), text, font_size=12, fill=palette.GREY[700]))
        bottom = max(bottom, y + 20 + 16 * len((note or "").split("\n")))
    for j, g in enumerate(groups):
        x0 = first + (gap if head else 0) + j * (col + gap)
        total = sum(n for _, n, _, _ in g["parts"]) or 1
        out.append(_text(x0, 14, g["title"], font_size=13, font_weight=600)
                   + _text(x0, 30, g["note"], font_size=11.5, fill=palette.GREY[700]))
        x, y = x0, 40
        edge = f' stroke="{palette.GREY[900]}" stroke-width="0.75"' if g.get("outline") else None
        for name, n, fill, href in g["parts"]:
            w = col * n / total
            out.append(_rect(x, y, w, 24, fill, f"{g['title']}: {name}, {n:,} SNP{'' if n == 1 else 's'} ({share_label(n, total)})",
                             href, edge or f' stroke="{palette.edge(fill) or palette.WHITE}"'))
            if w > 8.5 * len(f"{n:,}") + 8:
                out.append(_text(x + w / 2, y + 16.5, f"{n:,}", "middle", fill=palette.text_on(fill), font_weight=600,
                                 font_size=12, pointer_events="none"))
            x += w
        y += 24
        if g.get("background"):
            x = x0
            for name, share, fill in g["background"]:
                out.append(_rect(x, y + 3, col * share, 5, fill, f"Public sites: {name}, {share_label(share, 1)}",
                                 extra=f' stroke="{palette.WHITE}" stroke-width="0.5"'))
                x += col * share
            y += 8
        labels = [f"{name}: {n:,} ({share_label(n, total)})" for name, n, _, _ in g["parts"]]
        wide = lambda text: 16 + 5.6 * len(text)  # a swatch and the text, a little wider than it draws at 11.5 px
        second = max([col / 2] + [wide(t) + 16 for t in labels[::2]])  # two columns when they fit, else one
        cols = 2 if all(second + wide(t) <= col for t in labels[1::2]) else 1
        for i, ((name, n, fill, href), label) in enumerate(zip(g["parts"], labels)):
            lx, ly = x0 + (i % cols) * second, y + 12 + (i // cols) * line
            out.append(_a(href, f'<rect x="{lx:.0f}" y="{ly}" width="11" height="11" fill="{fill}" '
                                f'stroke="{palette.GREY[900 if g.get("outline") else 500]}"/>'
                                + _text(lx + 16, ly + 9.5, label, font_size=11.5)))
        bottom = max(bottom, y + 12 + -(-len(labels) // cols) * line)
    return svg(width, bottom + 4, title, desc, "".join(out), synthetic)


def ideogram(chroms, bins, chrom_tiers, title, desc="", synthetic=False, link=None, chip=None, chip_label="chip", width=580):
    """Chromosomes to scale, each 1 Mb bin that holds SNPs shaded: grey when none is in tier 1-2, else blue, darker
    with more tier 1-2 SNPs (a log scale up to the busiest bin); on the right each chromosome's SNP count and its tier
    1-2 SNPs as a bar. chroms: [(chrom, length)]; bins: [[chrom, bin, n1, n2, n3, n4]]; chrom_tiers: {chrom: {tier: n}};
    link(chrom, start, end, tier) -> href (start None: the whole chromosome); chip: [[chrom, mb, n]] markers of a
    reference chip per 1 Mb bin, drawn as ticks under each chromosome."""
    left, gap, count_w, bar_w, number_w = 24, 10, 44, 64, 42
    track = width - left - gap - count_w - 10 - bar_w - number_w
    top, row = 34, 16
    longest = max([size for _, size in chroms] + [1])
    scale = track / longest
    y_of = {c: top + i * row for i, (c, _) in enumerate(chroms)}
    top12 = {c: sum(int((chrom_tiers.get(c) or {}).get(t, 0)) for t in ("1", "2")) for c, _ in chroms}
    most_bin = max([n[0] + n[1] for _, _, *n in bins] + [1])
    most_chrom = max(list(top12.values()) + [1])
    cx, bx = left + track + gap + count_w, left + track + gap + count_w + 10

    def shade(k):  # tier 1-2 SNPs in a bin -> a blue from light (1) to the darkest tier blue (the busiest bin)
        return mix(palette.TIERS[3][0], palette.TIERS[1][0], 0.45 + 0.55 * math.log1p(k) / math.log1p(most_bin))

    md = {"class": "sp-md"}  # portal.css enlarges these on phones, where the figure is drawn at about half size
    parts = [_text(left - 6, 12, "Mb", "end", fill=palette.GREY[700], font_size=11),
             _text(cx, 26, "SNPs", "end", fill=palette.GREY[700], font_size=11, **md),
             _text(bx, 26, f"score {cuts()[1]}+", fill=palette.GREY[700], font_size=11, **md)]
    for mb in range(0, int(longest / 1e6) + 1, 20):
        x = left + mb * 1e6 * scale
        parts.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="16" y2="{top + len(chroms) * row - 4}" stroke="{palette.GREY[200]}"/>'
                     + _text(x, 12, mb, "middle", fill=palette.GREY[700], font_size=11))
    for chrom, size in chroms:
        y = y_of[chrom]
        total = sum(int(n) for n in (chrom_tiers.get(chrom) or {}).values())
        parts.append(_a(link and link(chrom, None, None, None), _text(left - 6, y + 9.5, chrom, "end", font_size=11.5, **md))
                     + f'<rect x="{left}" y="{y + 1}" width="{size * scale:.1f}" height="10" rx="3" fill="{palette.WHITE}" '
                       f'stroke="{palette.GREY[300]}"/>'
                     + _text(cx, y + 9.5, f"{total:,}", "end", font_size=11.5, fill=palette.GREY[700 if total else 500], **md))
        k = top12[chrom]
        if k:
            parts.append(_rect(bx, y + 2, max(1.0, bar_w * k / most_chrom), 8, palette.TIERS[2][0],
                               f"Chromosome {chrom}: {k:,} of {total:,} SNPs score {cuts()[1]}+", link and link(chrom, None, None, "1-2")))
        parts.append(_text(bx + bar_w + number_w, y + 9.5, f"{k:,}", "end", font_size=11.5, fill=palette.GREY[900 if k else 500], **md))
    w = max(1e6 * scale, 2.5)  # a lone SNP's bin stays visible
    for chrom, b, *n in sorted(bins, key=lambda x: x[2] + x[3]):  # blue bins over grey ones
        if chrom not in y_of:
            continue
        k = n[0] + n[1]
        tip = (f"{chrom}:{b}-{b + 1} Mb: {sum(n):,} SNPs (" + ", ".join(f"score {bands()[t]}: {m:,}" for t, m in zip((1, 2, 3, 4), n) if m) + ")")
        parts.append(_rect(left + b * 1e6 * scale, y_of[chrom] + 1, w, 10, shade(k) if k else IDEOGRAM_OTHER, tip,
                           link and link(chrom, int(b * 1e6), int((b + 1) * 1e6), None)))
    for chrom, mb, n in chip or ():
        if chrom in y_of:
            parts.append(_rect(left + mb * 1e6 * scale, y_of[chrom] + 12, w, 3, palette.GREY[700],
                               f"{chrom}:{mb}-{mb + 1} Mb: {n:,} {chip_label} markers"))
    y = top + len(chroms) * row + 8
    steps = sorted({1, most_bin} | ({round(math.sqrt(most_bin))} if most_bin > 3 else set()))
    ph = {"class": "sp-ph"}  # one legend line across the figure (G, 2026-11-27): the grey, then the blue scale
    other = f"SNPs, none scoring {cuts()[1]}+"
    legend = [f'<rect x="{left}" y="{y}" width="12" height="12" fill="{IDEOGRAM_OTHER}" stroke="{palette.GREY[500]}"/>'
              + _text(left + 18, y + 10.5, other, font_size=12, **ph)]
    x = left + 18 + 6.6 * len(other) + 28
    for s in steps:  # the scale, then what it counts
        legend.append(f'<rect x="{x}" y="{y}" width="12" height="12" fill="{shade(s)}"/>' + _text(x + 18, y + 10.5, f"{s:,}", font_size=12, **ph))
        x += 34 + 12 * len(f"{s:,}")
    legend.append(_text(x, y + 10.5, f"SNPs scoring {cuts()[1]}+ per Mb", font_size=12, **ph))
    parts += legend
    if chip:
        y += 22
        parts.append(f'<rect x="{left}" y="{y + 4}" width="12" height="3" fill="{palette.GREY[700]}"/>'
                     + _text(left + 18, y + 10.5, f"{chip_label}: 1 Mb bins with markers", font_size=12, **ph))
    return svg(width, y + 18, title, desc, "".join(parts), synthetic)


def heatmap(rows, title, desc="", synthetic=False, link=None, scale_max=None):
    """Share of SNPs active per condition, one row per tissue (plus the embryo stages), with the fold over the
    background printed when known. rows: [(group, colour, [(label, condition, share, fold or None, in preset)])];
    link(condition) -> href. Darker = higher share; outlined = one of the trait's conditions."""
    left, cw, ch, pad, top = 100, 66, 44, 5, 6
    ncol = max([len(cells) for _, _, cells in rows] + [1])
    width = left + ncol * (cw + pad)
    top_share = scale_max or max([share for _, _, cells in rows for _, _, share, _, _ in cells] + [0.01])
    parts = []
    for i, (group, colour, cells) in enumerate(rows):
        y = top + i * (ch + pad)
        parts.append(f'<circle cx="8" cy="{y + ch / 2:.1f}" r="5" fill="{colour}"/>' + _text(18, y + ch / 2 + 4, group))
        for j, (label, condition, share, fold, chosen) in enumerate(cells):
            x = left + j * (cw + pad)
            fill = mix(palette.GREY[50], palette.TIERS[1][0], share / top_share)
            ink = palette.text_on(fill)
            tip = f"{group} {label}: {100 * share:.1f}% of SNPs active" + (f", {fold:.1f}× the public background" if fold else "") \
                + (" (a chosen condition)" if chosen else "")
            stroke = (f' stroke="{palette.GREY[900]}" stroke-width="2.5"' if chosen else f' stroke="{palette.GREY[200]}"')
            cell = _rect(x, y, cw, ch, fill, tip, extra=stroke) + "".join([
                _text(x + cw / 2, y + 12, label, "middle", fill=ink, font_size=11, pointer_events="none"),
                _text(x + cw / 2, y + 26.5, f"{100 * share:.1f}%", "middle", fill=ink, font_weight=600, pointer_events="none"),
                _text(x + cw / 2, y + 39, f"{fold:.1f}×" if fold else "", "middle", fill=ink, font_size=11, pointer_events="none")])
            parts.append(_a(link and link(condition), cell))
    y = top + len(rows) * (ch + pad) + 4
    steps = [i / 4 for i in range(5)]
    for k, t in enumerate(steps):
        parts.append(f'<rect x="{left + k * 22}" y="{y}" width="22" height="10" fill="{mix(palette.GREY[50], palette.TIERS[1][0], t)}"/>')
    parts.append(_text(left - 4, y + 9.5, "0%", "end", font_size=11) + _text(left + 5 * 22 + 4, y + 9.5, f"{100 * top_share:.1f}%", font_size=11)
                 + _text(left, y + 27, "×: fold over the public background", font_size=11, fill=palette.GREY[700]))
    return svg(width, y + 33, title, desc, "".join(parts), synthetic)


def hbars(rows, title, desc="", synthetic=False, legend=None, unit="SNPs"):
    """Horizontal bars, optionally stacked, with an optional tick per row (e.g. the background's expected value).
    rows: [{label, segments: [(value, fill, tooltip, href)], tick: (value, tooltip) or None, note: text after the
    bar (default: the total), href: link for the label}]. legend: [(fill, label)]."""
    left = 14 + 6.6 * max([len(r["label"]) for r in rows] + [8])  # room for the longest label
    bar_w, right, row, top = 400, 90, 22, 4
    width = round(left + bar_w + right)
    top_value = max([sum(s[0] for s in r["segments"]) for r in rows] + [(r.get("tick") or (0,))[0] for r in rows] + [1])
    parts = []
    for i, r in enumerate(rows):
        y = top + i * row
        parts.append(_a(r.get("href"), _text(left - 8, y + 12, r["label"], "end")))
        x = left
        for value, fill, tip, href in r["segments"]:
            w = bar_w * value / top_value
            if w > 0:
                edge = f' stroke="{palette.GREY[500]}" stroke-width="0.4"' if fill in (palette.TIERS[4][0], palette.WHITE) else ""
                parts.append(_rect(x, y + 2, max(w, 0.8), 14, fill, tip, href, edge))
                x += w
        total = sum(s[0] for s in r["segments"])
        parts.append(_text(x + 5, y + 13, r.get("note", f"{total:,}"), font_size=11, fill=palette.GREY[700]))
        if r.get("tick"):
            value, tip = r["tick"]
            tx = left + bar_w * value / top_value
            parts.append(f'<line x1="{tx:.1f}" x2="{tx:.1f}" y1="{y}" y2="{y + 18}" stroke="{palette.GREY[900]}" stroke-width="2">'
                         f'<title>{escape(tip)}</title></line>')
    y = top + len(rows) * row + 6
    parts.append(f'<line x1="{left}" x2="{left}" y1="{top}" y2="{y - 6}" stroke="{palette.GREY[300]}"/>')
    if legend:
        parts.append(_legend(legend, left, y))
        y += 18
    return svg(width, y + 2, title, desc, "".join(parts), synthetic)


def histogram(bars, title, desc="", synthetic=False, axis=None):
    """Vertical bars: bars [(label, value, fill, tooltip, href, tick value or None)], with a gap before a bar
    labelled 'none'; a tick marks e.g. the count expected from a background. axis: the x-axis caption."""
    left, top, height, bw, gap = 54, 10, 140, 40, 6
    width = left + len(bars) * (bw + gap) + 30
    top_value = nice_ceiling(max([b[1] for b in bars] + [b[5] or 0 for b in bars] + [1]))
    parts = [f'<line x1="{left - 4}" x2="{width - 10}" y1="{top + height}" y2="{top + height}" stroke="{palette.GREY[500]}"/>']
    for v in (0, top_value // 2, top_value) if top_value >= 2 else (0, top_value):  # integer counts on a 1-2-5 grid
        y = top + height - height * v / top_value
        parts.append(f'<line x1="{left - 4}" x2="{left}" y1="{y:.1f}" y2="{y:.1f}" stroke="{palette.GREY[500]}"/>'
                     + _text(left - 8, y + 3.5, f"{v:,}", "end", font_size=11, fill=palette.GREY[700]))
    x = left
    for label, value, fill, tip, href, tick in bars:
        if label == "none":
            x += 14
        h = height * value / top_value
        parts.append(_rect(x, top + height - h, bw, max(h, 0.5), fill, tip, href)
                     + _text(x + bw / 2, top + height + 14, label, "middle", font_size=11))
        if tick is not None:
            ty = top + height - height * tick / top_value
            parts.append(f'<line x1="{x - 2:.1f}" x2="{x + bw + 2:.1f}" y1="{ty:.1f}" y2="{ty:.1f}" stroke="{palette.GREY[900]}" '
                         f'stroke-width="2" pointer-events="none"/>')
        x += bw + gap
    if axis:
        parts.append(_text(left, top + height + 32, axis, font_size=11, fill=palette.GREY[700]))
    return svg(width, top + height + 40, title, desc, "".join(parts), synthetic)


STRIP = 240  # the fold strips' and their axis's width: one scale for every model's row


def fold_strip(values, mean, colour, scale, title, width=STRIP):
    """A sequence model's fold models on one axis (G, 2026-11-29: "show the mean point as a line among the 5 fold
    values"; 2026-11-30: in the place of the bars, one row per model): each fold model's log2 fold change a grey dot,
    their mean a line in `colour`, no change a thin grey line. `scale` is the largest |value| of the models shown, so
    the rows compare; fold_axis draws their axis. An inline SVG with a title."""
    h, pad = 20, 14  # room for the axis's end labels
    half = (width - 2 * pad) / 2
    x = lambda v: pad + half * (1 + (max(-1.0, min(1.0, v / scale)) if scale else 0.0))
    out = [f'<svg class="sp-folds" viewBox="0 0 {width} {h}" width="{width}" height="{h}" role="img" aria-label="{escape(title)}">'
           f'<title>{escape(title)}</title>',
           f'<line x1="{pad}" x2="{width - pad}" y1="{h / 2}" y2="{h / 2}" stroke="{palette.GREY[200]}"/>',
           f'<line x1="{x(0):.1f}" x2="{x(0):.1f}" y1="2" y2="{h - 2}" stroke="{palette.GREY[500]}" stroke-width="0.8"/>']
    for i, v in enumerate(values):  # a little apart in height, so that folds that agree stay visible
        out.append(f'<circle cx="{x(v):.1f}" cy="{h / 2 + (-3, 3, -1.2, 1.2, 0)[i % 5]:.1f}" r="3" fill="{palette.GREY[700]}" '
                   f'fill-opacity="0.7"/>')
    out.append(f'<line x1="{x(mean):.1f}" x2="{x(mean):.1f}" y1="1" y2="{h - 1}" stroke="{colour}" stroke-width="2.4"/>')
    return "".join(out) + "</svg>"


def fold_axis(scale, width=STRIP):
    """The fold strips' axis, drawn over them: its name, then no change at the middle and the largest round log2 fold
    change within `scale` at each side, the same mapping as fold_strip."""
    h, pad = 32, 14  # room for the axis's end labels
    half = (width - 2 * pad) / 2
    step = max([m * 10 ** k for k in range(-3, 2) for m in (1, 2, 5) if m * 10 ** k <= scale] or [scale])
    out = [f'<svg class="sp-folds" viewBox="0 0 {width} {h}" width="{width}" height="{h}" role="img" '
           f'aria-label="log2 fold change from {-step:g} to {step:g}"><title>log2 fold change, alt vs ref allele</title>'
           + _text(width / 2, 10, "log2 fold change", "middle", font_size=10.5, fill=palette.GREY[700])]
    for v in (-step, 0, step):
        x = pad + half * (1 + v / scale)
        out.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{h - 5}" y2="{h}" stroke="{palette.GREY[500]}"/>'
                   + _text(x, h - 8, "0" if not v else f"{v:+g}".replace("-", "\u2212"), "middle", font_size=10.5, fill=palette.GREY[700]))
    return "".join(out) + "</svg>"


def profiles(ref, alt, ref_allele, alt_allele, colour, title, desc="", zoom=75, smooth=11, width=580):
    """A sequence model's predicted signal around a SNP with each allele: the ref allele as a grey area and the alt
    allele as a line in `colour`. Left: the model's whole output window (the SNP at its middle, marked), as a running
    mean over `smooth` bases, since base-by-base cut predictions are too spiky to compare at that width. Right: `zoom`
    bp either side of the SNP, base by base. Each panel has its own scale. ref, alt: the predicted signal per base."""
    n, mid, top, height = len(ref), len(ref) // 2, 24, 84
    grey = palette.GREY[500]
    body = [_legend([(palette.GREY[300], f"ref allele {ref_allele}"), (colour, f"alt allele {alt_allele}")], 44, 2)]

    def mean(values):  # a centred running mean, shorter at the two ends
        h = smooth // 2
        return [sum(values[max(0, i - h):i + h + 1]) / len(values[max(0, i - h):i + h + 1]) for i in range(len(values))]

    def panel(x0, w, a, b, caption, ticks, running=False):
        r, v = (mean(ref)[a:b], mean(alt)[a:b]) if running else (ref[a:b], alt[a:b])
        peak = max(max(r), max(v), 1e-9)
        px = lambda i: x0 + w * (i + 0.5) / len(r)
        py = lambda y: top + height - height * y / peak
        area = " ".join(f"{px(i):.1f},{py(y):.1f}" for i, y in enumerate(r))
        line = " ".join(f"{px(i):.1f},{py(y):.1f}" for i, y in enumerate(v))
        out = [f'<polygon points="{x0:.1f},{top + height} {area} {x0 + w:.1f},{top + height}" fill="{palette.GREY[300]}"/>',
               f'<polyline points="{line}" fill="none" stroke="{colour}" stroke-width="1.3"/>',
               f'<line x1="{x0}" x2="{x0 + w}" y1="{top + height}" y2="{top + height}" stroke="{grey}"/>',
               f'<line x1="{px(mid - a):.1f}" x2="{px(mid - a):.1f}" y1="{top - 2}" y2="{top + height + 4}" stroke="{palette.GREY[900]}" '
               f'stroke-width="0.8" stroke-dasharray="3 2"><title>the SNP</title></line>',
               _text(x0 - 4, top + 8, f"{peak:.2g}", "end", font_size=10, fill=palette.GREY[700]),
               _text(x0 - 4, top + height + 3, "0", "end", font_size=10, fill=palette.GREY[700])]
        for offset in ticks:
            x = px(mid + offset - a)
            out.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{top + height}" y2="{top + height + 4}" stroke="{grey}"/>'
                       + _text(x, top + height + 15, "SNP" if not offset else f"{offset:+d}", "middle", font_size=10, fill=palette.GREY[700]))
        out.append(_text(x0 + w / 2, top + height + 30, caption, "middle", font_size=11, fill=palette.GREY[700]))
        return "".join(out)
    left = width - 44 - 36 - 190
    body.append(panel(44, left, 0, n, f"the model's {n:,} bp around the SNP ({smooth}-bp running mean)", (-400, -200, 0, 200, 400), True))
    body.append(panel(44 + left + 36, 190, mid - zoom, mid + zoom + 1, f"{zoom} bp either side, base by base", (-zoom + 25, 0, zoom - 25)))
    return svg(width, top + height + 38, title, desc, "".join(body))


def nice_ceiling(x):
    """The smallest 1, 2 or 5 x 10^k (an int) at least x: axis maxima such as 10,000 instead of 8,117.64."""
    k = 1
    while True:
        for m in (1, 2, 5):
            if m * k >= x:
                return m * k
        k *= 10


def placeholder(width, height, title, message):
    """A labelled empty frame for figures that arrive in a later step."""
    body = (f'<rect x="0.5" y="0.5" width="{width - 1}" height="{height - 1}" fill="{palette.GREY[50]}" '
            f'stroke="{palette.GREY[300]}" stroke-dasharray="4 3"/>'
            f'<text x="{width / 2:.0f}" y="{height / 2:.0f}" text-anchor="middle" fill="{palette.GREY[700]}">{escape(message)}</text>')
    return svg(width, height, title, message, body)
