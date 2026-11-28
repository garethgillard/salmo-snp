"""SVG to a one-page vector PDF in plain Python (re, zlib, xml.etree; no dependency), for the Locus browser's download
(G, 2026-11-28: "download a pdf ... all the tracks that are open, up to date with what we show": portal.js gathers the
tracks as shown into one SVG, locus.locus_pdf converts it) and the figure behind it.

It draws the subset of SVG the portal's figures and the browser's tracks use: svg (nested, with viewBox), g and a with
transform, opacity and clip-path; rect (with rx), line, path (M L H V C Z, absolute and relative), polygon, polyline,
circle; text with anchors, weights, italic, monospace and a stroke halo; fill and stroke as hex, rgb() or rgba(), their
opacities, stroke-dasharray, hatch <pattern>s and <clipPath>s of shapes. Text is the PDF's base-14 Helvetica (Courier
for monospace) with widths from its metrics, so it is selectable; title, desc and defs are not drawn. Anything else is
left out (strict=True raises instead, for the tests). One page as big as the SVG, 1 px = 0.75 pt, scaled to fit the
PDF's largest page."""
from __future__ import annotations

import math
import re
import zlib
import xml.etree.ElementTree as ET

# Helvetica and Helvetica-Bold widths (1/1000 em) of the characters 32-126; Oblique as upright, Courier 600
HELV = ([278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278] + [556] * 10 + [278, 278, 584, 584, 584, 556, 1015]
        + [667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611]
        + [278, 278, 278, 469, 556, 333] + [556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333, 500,
                                            278, 556, 500, 722, 500, 500, 500] + [334, 260, 334, 584])
BOLD = ([278, 333, 474, 556, 556, 889, 722, 238, 333, 333, 389, 584, 278, 333, 278, 278] + [556] * 10 + [333, 333, 584, 584, 584, 611, 975]
        + [722, 722, 722, 722, 667, 611, 778, 722, 278, 556, 722, 611, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611]
        + [333, 278, 333, 584, 556, 333] + [556, 611, 556, 611, 556, 333, 611, 611, 278, 278, 556, 278, 889, 611, 611, 611, 611, 389, 556,
                                            333, 611, 556, 778, 556, 556, 500] + [389, 280, 389, 584])
CP1252 = {0xB7: 278, 0x85: 1000, 0x96: 556, 0x97: 1000, 0xD7: 584, 0xB1: 584, 0xB5: 556, 0xB0: 400, 0x91: 222, 0x92: 222, 0x93: 333,
          0x94: 333, 0x95: 350, 0xA0: 278}
SYMBOL = {"→": (0xAE, 987), "←": (0xAC, 987), "−": (0x2D, 549), "≥": (0xB3, 549), "≤": (0xA3, 549), "↑": (0xAD, 603),
          "↓": (0xAF, 603), "Δ": (0x44, 612)}  # characters cp1252 lacks: the Symbol font has them
FONTS = ("Helvetica", "Helvetica-Bold", "Helvetica-Oblique", "Helvetica-BoldOblique", "Courier", "Courier-Bold", "Symbol")
NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
INHERIT = ("fill", "fill-opacity", "stroke", "stroke-width", "stroke-opacity", "stroke-dasharray", "font-size", "font-weight",
           "font-style", "font-family", "text-anchor", "paint-order", "stroke-linecap")
K = 0.5523  # a quarter circle as a Bezier curve
MAX_BYTES, MAX_ELEMENTS = 40_000_000, 500_000  # what one PDF converts at most (a 2 Mb window with every group open: ~1 MB)
MAX_PT = 14_400  # the largest page a PDF reader must show (200 inches)
DRAWN = {"svg", "g", "a", "rect", "line", "path", "polygon", "polyline", "circle", "text", "title", "desc", "defs", "clipPath",
         "pattern", "style", "metadata"}


def colour(v):
    """(r, g, b, alpha) in 0-1 of '#rgb', '#rrggbb', 'rgb()' or 'rgba()', else None ('none', a pattern)."""
    v = (v or "").strip()
    if v.startswith("#"):
        h = v[1:] if len(v) > 4 else "".join(c * 2 for c in v[1:])
        return int(h[0:2], 16) / 255, int(h[2:4], 16) / 255, int(h[4:6], 16) / 255, 1.0
    if v.startswith("rgb"):
        p = [float(x) for x in NUM.findall(v)]
        return p[0] / 255, p[1] / 255, p[2] / 255, p[3] if len(p) > 3 else 1.0
    return {"white": (1, 1, 1, 1.0), "black": (0, 0, 0, 1.0)}.get(v.lower())


def literal(b):
    """A PDF literal string's inside (Python 3.11: no backslashes inside f-string expressions)."""
    return bytes(b).replace(b"\\", b"\\\\").replace(b"(", b"\\(").replace(b")", b"\\)").decode("latin-1")


def f(x):
    return f"{x:.2f}".rstrip("0").rstrip(".") if x % 1 else str(int(x))


def matrices(t):
    """PDF cm operands of an SVG transform list."""
    out = []
    for name, args in re.findall(r"(\w+)\s*\(([^)]*)\)", t or ""):
        a = [float(x) for x in NUM.findall(args)]
        if name == "translate":
            out.append((1, 0, 0, 1, a[0], a[1] if len(a) > 1 else 0))
        elif name == "scale":
            out.append((a[0], 0, 0, a[1] if len(a) > 1 else a[0], 0, 0))
        elif name == "matrix":
            out.append(tuple(a))
        elif name == "rotate":
            c, s = math.cos(math.radians(a[0])), math.sin(math.radians(a[0]))
            out.append((c, s, -s, c, 0, 0))
    return out


def path_ops(d):
    """PDF path operators of SVG path data (M L H V C Z, absolute and relative)."""
    out, x, y, sx, sy, cmd = [], 0.0, 0.0, 0.0, 0.0, None
    tokens = re.findall(r"[MmLlHhVvCcZz]|" + NUM.pattern, d or "")
    i = 0
    while i < len(tokens):
        if tokens[i].isalpha():
            cmd = tokens[i]
            i += 1
            if cmd in "Zz":
                out.append("h")
                x, y = sx, sy
                continue
        n = {"M": 2, "L": 2, "H": 1, "V": 1, "C": 6}[cmd.upper()]
        a = [float(v) for v in tokens[i:i + n]]
        i += n
        rel = cmd.islower()
        if cmd in "Mm":
            x, y = (x + a[0], y + a[1]) if rel else (a[0], a[1])
            sx, sy = x, y
            out.append(f"{f(x)} {f(y)} m")
            cmd = "l" if rel else "L"  # further pairs are lines
        elif cmd in "LlHhVv":
            if cmd in "Ll":
                x, y = (x + a[0], y + a[1]) if rel else (a[0], a[1])
            elif cmd in "Hh":
                x = x + a[0] if rel else a[0]
            else:
                y = y + a[0] if rel else a[0]
            out.append(f"{f(x)} {f(y)} l")
        else:
            p = [(x + a[k], y + a[k + 1]) if rel else (a[k], a[k + 1]) for k in (0, 2, 4)]
            x, y = p[2]
            out.append(" ".join(f"{f(u)} {f(v)}" for u, v in p) + " c")
    return out


def rect_ops(x, y, w, h, rx=0.0):
    if not rx:
        return [f"{f(x)} {f(y)} {f(w)} {f(h)} re"]
    r = min(rx, w / 2, h / 2)
    k = r * K
    return [f"{f(x + r)} {f(y)} m", f"{f(x + w - r)} {f(y)} l", f"{f(x + w - r + k)} {f(y)} {f(x + w)} {f(y + r - k)} {f(x + w)} {f(y + r)} c",
            f"{f(x + w)} {f(y + h - r)} l", f"{f(x + w)} {f(y + h - r + k)} {f(x + w - r + k)} {f(y + h)} {f(x + w - r)} {f(y + h)} c",
            f"{f(x + r)} {f(y + h)} l", f"{f(x + r - k)} {f(y + h)} {f(x)} {f(y + h - r + k)} {f(x)} {f(y + h - r)} c",
            f"{f(x)} {f(y + r)} l", f"{f(x)} {f(y + r - k)} {f(x + r - k)} {f(y)} {f(x + r)} {f(y)} c", "h"]


def circle_ops(cx, cy, r):
    k = r * K
    return [f"{f(cx + r)} {f(cy)} m", f"{f(cx + r)} {f(cy + k)} {f(cx + k)} {f(cy + r)} {f(cx)} {f(cy + r)} c",
            f"{f(cx - k)} {f(cy + r)} {f(cx - r)} {f(cy + k)} {f(cx - r)} {f(cy)} c",
            f"{f(cx - r)} {f(cy - k)} {f(cx - k)} {f(cy - r)} {f(cx)} {f(cy - r)} c",
            f"{f(cx + k)} {f(cy - r)} {f(cx + r)} {f(cy - k)} {f(cx + r)} {f(cy)} c", "h"]


class Writer:
    def __init__(self, root, strict=False):
        self.root, self.strict = root, strict
        self.ids = {e.get("id"): e for e in root.iter() if e.get("id")}
        self.out, self.alphas, self.fonts = [], {}, {}

    def num(self, e, name, default=0.0):
        v = NUM.match((e.get(name) or "").strip())
        return float(v.group()) if v else default

    def gs(self, fill_a, stroke_a):  # an ExtGState for these opacities
        if fill_a >= 0.999 and stroke_a >= 0.999:
            return "/G0 gs"
        key = (round(fill_a, 3), round(stroke_a, 3))
        name = self.alphas.setdefault(key, f"G{len(self.alphas) + 1}")
        return f"/{name} gs"

    def font(self, st):
        family, bold = (st.get("font-family") or "").lower(), str(st.get("font-weight") or "") in ("bold", "600", "700", "800", "900")
        italic = st.get("font-style") == "italic"
        name = ("Courier-Bold" if bold else "Courier") if "mono" in family or "menlo" in family or "courier" in family else \
            ("Helvetica-BoldOblique" if italic else "Helvetica-Bold") if bold else ("Helvetica-Oblique" if italic else "Helvetica")
        return name, self.fonts.setdefault(name, f"F{FONTS.index(name) + 1}")

    def draw(self, e, st, opacity=1.0):
        tag = e.tag.replace("{http://www.w3.org/2000/svg}", "")
        if tag not in DRAWN:
            if self.strict:
                raise ValueError(f"SVG element <{tag}> is not drawn")
            return
        if tag in ("title", "desc", "defs", "clipPath", "pattern", "style", "metadata"):
            return
        st = {**st, **{k: e.get(k) for k in INHERIT if e.get(k) is not None}}
        opacity *= float(e.get("opacity") or 1)
        out = self.out
        out.append("q")
        for m in matrices(e.get("transform")):
            out.append(" ".join(f(v) for v in m) + " cm")
        if e.get("clip-path"):
            clip = self.ids.get(e.get("clip-path")[5:-1])
            if clip is not None:
                for c in clip:
                    out += self.shape(c) or []
                out.append("W n")
        if tag == "svg":
            x, y, w, h = (self.num(e, k) for k in ("x", "y", "width", "height"))
            vb = [float(v) for v in NUM.findall(e.get("viewBox") or "")] or [0, 0, w, h]
            out += [f"{f(x)} {f(y)} {f(w)} {f(h)} re W n"] if e is not self.root else []
            sx, sy = w / (vb[2] or 1), h / (vb[3] or 1)
            if e.get("preserveAspectRatio") != "none":
                sx = sy = min(sx, sy)
            out.append(f"{f(sx)} 0 0 {f(sy)} {f(x - vb[0] * sx)} {f(y - vb[1] * sy)} cm")
        if tag in ("svg", "g", "a"):
            for c in e:
                self.draw(c, st, opacity)
        elif tag == "text":
            self.text(e, st, opacity)
        else:
            self.paint(e, tag, st, opacity)
        out.append("Q")

    def shape(self, e):
        tag, n = e.tag.replace("{http://www.w3.org/2000/svg}", ""), lambda k: self.num(e, k)
        if tag == "rect":
            return rect_ops(n("x"), n("y"), n("width"), n("height"), n("rx"))
        if tag == "circle":
            return circle_ops(n("cx"), n("cy"), n("r"))
        if tag == "line":
            return [f"{f(n('x1'))} {f(n('y1'))} m", f"{f(n('x2'))} {f(n('y2'))} l"]
        if tag in ("polygon", "polyline"):
            p = [float(v) for v in NUM.findall(e.get("points") or "")]
            return [f"{f(p[0])} {f(p[1])} m"] + [f"{f(p[i])} {f(p[i + 1])} l" for i in range(2, len(p) - 1, 2)] + (["h"] if tag == "polygon" else [])
        if tag == "path":
            return path_ops(e.get("d"))
        return None

    def paint(self, e, tag, st, opacity):
        ops = self.shape(e)
        if not ops:
            return
        fill = None if tag == "line" else st.get("fill", "#000")
        stroke = st.get("stroke")
        fa = float(st.get("fill-opacity") or 1) * opacity
        sa = float(st.get("stroke-opacity") or 1) * opacity
        out = self.out
        if fill and fill.startswith("url("):  # a hatch: its lines, clipped to the shape
            pat = self.ids.get(fill[5:-1])
            if pat is not None:
                self.hatch(ops, pat, fa)
            fill = None
        fc, sc = colour(fill), colour(stroke)
        if fc:
            out.append(f"{f(fc[0])} {f(fc[1])} {f(fc[2])} rg")
        if sc:
            out.append(f"{f(sc[0])} {f(sc[1])} {f(sc[2])} RG {f(float(st.get('stroke-width') or 1))} w")
            if st.get("stroke-dasharray") and st["stroke-dasharray"] != "none":
                out.append(f"[{' '.join(NUM.findall(st['stroke-dasharray']))}] 0 d")
            if st.get("stroke-linecap") == "round":
                out.append("1 J")
        if not fc and not sc:
            return
        out.append(self.gs(fa * (fc[3] if fc else 1), sa * (sc[3] if sc else 1)))
        out += ops
        out.append("B" if fc and sc else "f" if fc else "S")

    def hatch(self, ops, pat, alpha):
        line = next((c for c in pat if c.tag.endswith("line")), None)
        if line is None:
            return
        sc = colour(line.get("stroke")) or (0, 0, 0, 1)
        step = self.num(pat, "width", 6)
        self.out += ["q"] + ops + ["W n"] + [" ".join(f(v) for v in m) + " cm" for m in matrices(pat.get("patternTransform"))]
        self.out += [f"{f(sc[0])} {f(sc[1])} {f(sc[2])} RG {f(self.num(line, 'stroke-width', 1))} w", self.gs(1, alpha)]
        xs = [float(v) for o in ops for v in NUM.findall(o.rsplit(" ", 1)[0])]
        reach = max(abs(v) for v in xs) * 1.5 + 10  # the shape's corners in the rotated pattern space lie within this
        lo, hi = -reach, reach
        k = lo // step * step
        while k < hi:
            self.out.append(f"{f(k)} {f(lo)} m {f(k)} {f(hi)} l")
            k += step
        self.out += ["S", "Q"]

    def text(self, e, st, opacity):
        s = "".join([e.text or ""] + [(c.tail or "") for c in e]).strip("\n")  # the text, without its <title>
        if not s.strip():
            return
        size = float(NUM.match(str(st.get("font-size") or "12")).group())
        name, ref = self.font(st)
        runs, width = [], 0  # (font ref, bytes); width in 1/1000 em
        for ch in s:
            if ch in SYMBOL:
                code, w = SYMBOL[ch]
                font, b = self.fonts.setdefault("Symbol", "F7"), bytes([code])
            else:
                b = ch.encode("cp1252", "replace")
                font, code = ref, b[0]
                w = 600 if name.startswith("Courier") else (BOLD if "Bold" in name else HELV)[code - 32] if 32 <= code <= 126 else CP1252.get(code, 556)
            width += w
            if runs and runs[-1][0] == font:
                runs[-1][1] += b
            else:
                runs.append([font, bytearray(b)])
        x, y = self.num(e, "x"), self.num(e, "y")
        x -= {"middle": 0.5, "end": 1.0}.get(st.get("text-anchor"), 0) * width * size / 1000
        fc = colour(st.get("fill", "#000")) or (0, 0, 0, 1)
        body = " ".join(f"/{font} {f(size)} Tf ({literal(b)}) Tj"
                        for font, b in runs)
        halo = colour(st.get("stroke")) if st.get("paint-order") == "stroke" else None
        if halo:
            self.out += [f"{f(halo[0])} {f(halo[1])} {f(halo[2])} RG {f(float(st.get('stroke-width') or 1))} w 1 j", self.gs(1, opacity),
                         f"BT 1 0 0 -1 {f(x)} {f(y)} Tm 1 Tr {body} ET"]
        self.out += [f"{f(fc[0])} {f(fc[1])} {f(fc[2])} rg", self.gs(fc[3] * float(st.get('fill-opacity') or 1) * opacity, 1),
                     f"BT 1 0 0 -1 {f(x)} {f(y)} Tm 0 Tr {body} ET"]


def convert(svg_text, title="", strict=False):
    """PDF bytes of an SVG document: one page as big as the SVG (1 px = 0.75 pt), scaled down to MAX_PT at most. Raises
    ValueError for anything that is not a plain SVG of a size it converts."""
    if len(svg_text) > MAX_BYTES or "<!DOCTYPE" in svg_text or "<!ENTITY" in svg_text:
        raise ValueError("not an SVG this converts")
    try:
        root = ET.fromstring(svg_text)
    except ET.ParseError as e:
        raise ValueError(f"not an SVG: {e}") from None
    if root.tag.replace("{http://www.w3.org/2000/svg}", "") != "svg" or sum(1 for _ in root.iter()) > MAX_ELEMENTS:
        raise ValueError("not an SVG this converts")
    w = Writer(root, strict)
    vb = [float(v) for v in NUM.findall(root.get("viewBox") or "")]
    size = lambda k, i: float(NUM.match(root.get(k)).group()) if NUM.match(root.get(k) or "") else (vb[i] if len(vb) == 4 else 100.0)  # noqa: E731
    width, height = size("width", 2), size("height", 3)
    k = min(0.75, MAX_PT / max(width, height, 1))  # pt per px
    w.out.append(f"{f(k)} 0 0 {f(-k)} 0 {f(height * k)} cm")  # SVG units, y down
    w.draw(root, {"fill": "#000"})
    content = zlib.compress("\n".join(w.out).encode("latin-1"), 6)
    used = sorted(w.fonts.items(), key=lambda x: x[1])
    fonts = " ".join(f"/{ref} {6 + i} 0 R" for i, (name, ref) in enumerate(used))
    states = "/G0 << /ca 1 /CA 1 >> " + " ".join(f"/{n} << /ca {a} /CA {b} >>" for (a, b), n in w.alphas.items())
    objs = ["<< /Type /Catalog /Pages 2 0 R >>", "<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
            f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {f(width * k)} {f(height * k)}] /Contents 4 0 R "
            f"/Resources << /Font << {fonts} >> /ExtGState << {states} >> >> >>",
            None, f"<< /Title ({literal(title.encode('cp1252', 'replace'))}) /Producer (salmo-snp) >>"] + [
            f"<< /Type /Font /Subtype /Type1 /BaseFont /{name}" + ("" if name == "Symbol" else " /Encoding /WinAnsiEncoding") + " >>"
            for name, _ in used]
    out, offsets = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n"), []
    for i, o in enumerate(objs, 1):
        offsets.append(len(out))
        if o is None:
            out += f"{i} 0 obj\n<< /Length {len(content)} /Filter /FlateDecode >>\nstream\n".encode() + content + b"\nendstream\nendobj\n"
        else:
            out += f"{i} 0 obj\n{o}\nendobj\n".encode("latin-1")
    xref = len(out)
    out += f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n".encode() + "".join(f"{o:010d} 00000 n \n" for o in offsets).encode()
    out += f"trailer\n<< /Size {len(objs) + 1} /Root 1 0 R /Info 5 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode()
    return bytes(out)
