"""lib/pdf.py: SVG to a one-page vector PDF (the Locus browser's download, G 2026-11-28): every element kind the
portal's figures and tracks draw gives a valid PDF with the expected operators and selectable text; anything else is
refused or, strictly, raised."""
import re
import zlib

import pytest

from snpportal.lib import pdf

SVG = """<svg xmlns="http://www.w3.org/2000/svg" width="400" height="200" viewBox="0 0 400 200">
<defs><pattern id="h" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(-45)">
<line x1="0" y1="0" x2="0" y2="6" stroke="#1D1D1B" stroke-width="2"/></pattern><clipPath id="c"><rect x="0" y="0" width="200" height="100"/></clipPath></defs>
<title>hover text is not drawn</title>
<g transform="translate(10 5)" opacity="0.5" clip-path="url(#c)"><rect x="0" y="0" width="80" height="20" rx="4" fill="#0072BC"/></g>
<a href="x"><line x1="0" y1="50" x2="400" y2="50" stroke="rgb(29, 29, 27)" stroke-dasharray="3 2"/></a>
<path d="M10 60 l20 0 L40 80 H60 V90 C70 95 80 95 90 90 Z" fill="rgba(178, 24, 43, 0.5)" stroke="#000"/>
<polygon points="100,60 120,60 110,80" fill="#E66101"/><polyline points="130,60 140,80 150,60" fill="none" stroke="#000"/>
<circle cx="200" cy="70" r="8" fill="white" stroke="black"/><rect x="220" y="60" width="40" height="20" fill="url(#h)"/>
<svg x="300" y="60" width="50" height="20" viewBox="0 0 100 40"><rect width="100" height="40" fill="#2171B5"/></svg>
<text x="200" y="120" text-anchor="middle" font-size="14" font-weight="600">vgll3 → 28,997,500 ≥ 5</text>
<text x="10" y="150" font-family="Menlo, monospace" font-style="italic">ACGT</text>
<text x="10" y="180" stroke="white" stroke-width="3" paint-order="stroke" fill="#1D1D1B">halo</text>
</svg>"""


def content(data):
    stream = re.search(rb"stream\n(.*?)\nendstream", data, re.S).group(1)
    return zlib.decompress(stream).decode("latin-1")


def test_every_kind_draws():
    data = pdf.convert(SVG, title="Locus (test)", strict=True)
    assert data.startswith(b"%PDF-1.4") and data.rstrip().endswith(b"%%EOF")
    assert b"/MediaBox [0 0 300 150]" in data  # 1 px = 0.75 pt
    assert int(re.search(rb"startxref\n(\d+)", data).group(1)) == data.rindex(b"xref\n0 ")  # the cross-reference table is where it says
    ops = content(data)
    for op in (" re", " m", " l", " c", "W n", " cm", "[3 2] 0 d", "/Symbol", " Tj", "1 Tr", " gs"):
        assert op in ops or op.strip() in data.decode("latin-1"), op
    assert "(vgll3 ) Tj /F7" in ops and "( 28,997,500 )" in ops  # the arrow and ≥ from Symbol, the rest Helvetica
    assert b"/BaseFont /Helvetica-Bold" in data and b"/BaseFont /Courier" in data
    assert "hover text" not in ops


def test_refuses_what_it_does_not_convert():
    for bad in ("<!DOCTYPE svg [<!ENTITY x 'y'>]><svg/>", "<html/>", "not xml", "<svg" + " x" * 10):
        with pytest.raises(ValueError):
            pdf.convert(bad)
    with pytest.raises(ValueError):
        pdf.convert('<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10"><image href="a.png"/></svg>', strict=True)
    assert pdf.convert('<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10"><image href="a.png"/></svg>')  # left out


def test_a_tall_page_is_scaled_to_fit():
    data = pdf.convert('<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="40000"><rect width="10" height="10"/></svg>')
    assert b"/MediaBox [0 0 432 14400]" in data
