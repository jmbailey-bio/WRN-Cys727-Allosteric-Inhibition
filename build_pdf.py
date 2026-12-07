#!/usr/bin/env python3
"""Compile WRN_Cys727_Allosteric_Inhibition_Preprint.md + 4 print-legible 300-DPI figures
into a publication-typeset PDF via headless Google Chrome / Chromium, render every page to
.cache/pdf_pages/ via PyMuPDF, and audit font sizes and Unicode cleanliness.

100% portable: zero hardcoded user paths.
"""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown
import pymupdf

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "WRN_Cys727_Allosteric_Inhibition_Preprint.md"
PDF_PATH = BASE_DIR / "WRN_Cys727_Allosteric_Inhibition_Preprint.pdf"
CACHE_DIR = BASE_DIR / ".cache"
PAGES_DIR = CACHE_DIR / "pdf_pages"
TMP_HTML = CACHE_DIR / "manuscript_build.html"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
PAGES_DIR.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

PRINT_CSS = """
@page {
  size: letter;
  margin: 0.56in 0.56in 0.62in 0.56in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8.5pt;
    color: #4b5563;
  }
}
body {
  font-family: Georgia, "Times New Roman", serif;
  font-size: 9.25pt;
  line-height: 1.39;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 14.4pt;
  line-height: 1.22;
  color: #0f172a;
  margin-top: 0;
  margin-bottom: 6px;
  border-bottom: 2px solid #1e3a8a;
  padding-bottom: 5px;
}
h2 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 11.0pt;
  color: #1e3a8a;
  margin-top: 12px;
  margin-bottom: 5px;
  border-bottom: 0.75px solid #cbd5e1;
  padding-bottom: 2px;
  page-break-after: avoid;
}
h3 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 9.7pt;
  color: #1f2937;
  margin-top: 9px;
  margin-bottom: 3px;
  page-break-after: avoid;
}
p {
  margin-top: 0;
  margin-bottom: 6px;
  text-align: justify;
}
ul, ol {
  margin-top: 2px;
  margin-bottom: 6px;
  padding-left: 18px;
}
li {
  margin-bottom: 2.5px;
}
ol li {
  font-size: 8.55pt;
  line-height: 1.32;
}
code, pre {
  font-family: "SFMono-Regular", Menlo, Consolas, "Liberation Mono", monospace;
  font-size: 8.2pt;
  background: #f8fafc;
  padding: 0.5px 2px;
  border-radius: 2px;
  hyphens: none;
  -webkit-hyphens: none;
}
table {
  width: 100%;
  border-collapse: collapse;
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 7.35pt;
  line-height: 1.22;
  margin: 6px 0 10px 0;
  table-layout: auto;
  page-break-inside: auto;
}
thead {
  display: table-header-group;
}
tr {
  page-break-inside: avoid;
  break-inside: avoid;
}
th, td {
  border: 0.75px solid #cbd5e1;
  padding: 2.5px 4.0px;
  vertical-align: top;
  text-align: left;
}
th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
}
tbody tr:nth-child(even) {
  background: #fafbfc;
}
table code {
  font-size: 7.3pt;
  background: transparent;
  padding: 0;
  word-break: normal;
  overflow-wrap: break-word;
  hyphens: none;
  -webkit-hyphens: none;
}
.nowrap {
  white-space: nowrap;
}
figure {
  margin: 10px 0 13px 0;
  padding: 6px 8px;
  border: 0.75px solid #e2e8f0;
  background: #ffffff;
  page-break-inside: avoid;
  break-inside: avoid;
}
figure img {
  width: 100%;
  height: auto;
  display: block;
  margin: 0 auto 5px auto;
}
sub, sup {
  font-size: 7.3pt;
  line-height: 0;
}
.keep-table-together {
  break-inside: avoid;
  page-break-inside: avoid;
}
figcaption {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 7.8pt;
  line-height: 1.32;
  color: #334155;
  text-align: left;
}
blockquote {
  margin: 8px 0;
  padding: 6px 10px;
  background: #f8fafc;
  border-left: 3px solid #1e3a8a;
  font-size: 9.0pt;
  color: #1e293b;
}
"""


def find_chrome() -> str:
    for cand in CHROME_CANDIDATES:
        if cand and Path(cand).exists():
            return str(cand)
    raise FileNotFoundError("Headless Chrome/Chromium binary not found on system.")


def insert_smiles_wbr(html: str) -> str:
    """Insert <wbr> break hints STRICTLY after closing ')' and ']' outside protected SMILES tokens,
    and protect single-bond/functional tokens ('-n3', '[C@@H]', '(=O)', 'C(F)(F)F') from mid-token wrapping
    while preserving 100% character-for-character copy-paste & PDF extraction."""
    token_re = re.compile(r"(C\(F\)\(F\)F|C\(C\)\(F\)F|\(=O\)|\[[^\]]+\]|-[A-Za-z][A-Za-z0-9]*)")

    def _wrap_code(m: re.Match[str]) -> str:
        inner = m.group(1)
        if len(inner) >= 24 and any(c in inner for c in ("(", ")", "=", "[", "]", "c1", "n1")):
            parts: list[str] = []
            pos = 0
            for tm in token_re.finditer(inner):
                if tm.start() > pos:
                    plain = inner[pos:tm.start()]
                    # Inject <wbr> STRICTLY after closing ')' and ']' ONLY
                    parts.append(re.sub(r"([)\]])", r"\1<wbr>", plain))
                tok = tm.group(0)
                suffix = "<wbr>" if tok.endswith((")", "]")) else ""
                parts.append(f'<span class="nowrap">{tok}</span>{suffix}')
                pos = tm.end()
            if pos < len(inner):
                plain = inner[pos:]
                parts.append(re.sub(r"([)\]])", r"\1<wbr>", plain))
            return f"<code>{''.join(parts)}</code>"
        return m.group(0)

    return re.sub(r"<code>([^<]+)</code>", _wrap_code, html)


def embed_figures_base64(html: str) -> str:
    """Convert Markdown <p><img src="figures/..." alt="..."></p> followed by caption paragraph into <figure> with base64 PNG."""
    def _repl(m: re.Match[str]) -> str:
        alt_txt = m.group(1)
        rel_src = m.group(2)
        cap_html = m.group(3)
        img_path = BASE_DIR / rel_src
        if not img_path.exists():
            raise FileNotFoundError(f"Referenced figure not found: {rel_src}")
        b64 = base64.b64encode(img_path.read_bytes()).decode("ascii")
        return (
            f'<figure><img src="data:image/png;base64,{b64}" alt="{alt_txt}"/>'
            f"<figcaption>{cap_html}</figcaption></figure>"
        )

    pattern = re.compile(
        r'<p><img\s+alt="([^"]*)"\s+src="(figures/[^"]+\.png)"\s*/?></p>\s*<p>(<strong>Figure\s+\d+.*?)</p>',
        re.DOTALL,
    )
    html_new, n_sub = pattern.subn(_repl, html)
    if n_sub < 4:
        # Also handle src-before-alt ordering
        pattern2 = re.compile(
            r'<p><img\s+src="(figures/[^"]+\.png)"\s+alt="([^"]*)"\s*/?></p>\s*<p>(<strong>Figure\s+\d+.*?)</p>',
            re.DOTALL,
        )
        html_new = pattern2.sub(
            lambda m: _repl(re.match(r"(.*)", m.group(2))) if False else (
                f'<figure><img src="data:image/png;base64,{base64.b64encode((BASE_DIR / m.group(1)).read_bytes()).decode("ascii")}" alt="{m.group(2)}"/>'
                f"<figcaption>{m.group(3)}</figcaption></figure>"
            ),
            html_new,
        )
    return html_new


def audit_pdf(pdf_path: Path) -> None:
    doc = pymupdf.open(str(pdf_path))
    n_pages = len(doc)
    # Clear old rendered pages
    for old in PAGES_DIR.glob("page_*.png"):
        old.unlink()

    min_non_sup = 999.0
    min_span_info = ""
    ufffd_count = 0
    local_path_hits = 0

    for pno in range(n_pages):
        page = doc[pno]
        pix = page.get_pixmap(dpi=150)
        pix.save(str(PAGES_DIR / f"page_{pno + 1:02d}.png"))

        txt = page.get_text("text")
        ufffd_count += txt.count("\ufffd")
        if "/Users/" in txt or "/home/" in txt:
            local_path_hits += 1

        d = page.get_text("dict")
        for blk in d.get("blocks", []):
            for line in blk.get("lines", []):
                for sp in line.get("spans", []):
                    stxt = sp.get("text", "").strip()
                    if not stxt:
                        continue
                    sz = float(sp.get("size", 99.0))
                    flags = int(sp.get("flags", 0))
                    # Exclude superscripts (bit 0 in PyMuPDF flags = 1) or tiny single-char footnote markers
                    is_sup = bool(flags & 1) or (len(stxt) <= 4 and all(c in "⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺0123456789-*†‡" for c in stxt) and sz < 6.5)
                    if not is_sup and sz < min_non_sup:
                        min_non_sup = sz
                        min_span_info = f"p.{pno + 1} ({sz:.2f} pt): {stxt[:50]!r}"

    doc.close()
    print(f"[PDF AUDIT] Pages: {n_pages} | Min non-superscript font: {min_non_sup:.2f} pt ({min_span_info})")
    print(f"[PDF AUDIT] U+FFFD count: {ufffd_count} | Hardcoded path pages: {local_path_hits}")
    if ufffd_count > 0:
        raise RuntimeError(f"Found {ufffd_count} U+FFFD replacement characters in compiled PDF!")
    if local_path_hits > 0:
        raise RuntimeError("Found hardcoded local user path in compiled PDF!")
    if min_non_sup < 6.8:
        print(f"[WARN] Minimum non-superscript font size {min_non_sup:.2f} pt is below 6.8 pt!", file=sys.stderr)


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body_html = markdown.markdown(md_text, extensions=["tables", "fenced_code", "smarty"])
    body_html = embed_figures_base64(body_html)
    body_html = insert_smiles_wbr(body_html)

    # Keep Table 1 caption + all 14 rows intact on a single page (never orphan rows across page break)
    body_html = re.sub(
        r"(<p><strong>Table 1\.</strong>.*?</p>\s*<table>.*?</table>)",
        r'<div class="keep-table-together">\1</div>',
        body_html,
        count=1,
        flags=re.DOTALL,
    )

    # Prevent awkward mid-expression breaks on ROR/CI, scientific exponents (Unicode or HTML), Å units, and MSI-H tags
    body_html = re.sub(r"(\d+\.\d+\s*×\s*10(?:<sup>[^<]+</sup>|[⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+))", r'<span class="nowrap">\1</span>', body_html)
    body_html = re.sub(r"(\d+\.\d+\s*\(\d+\.\d+[–-]\d+\.\d+\))", r'<span class="nowrap">\1</span>', body_html)
    body_html = re.sub(r"\((\d+\.\d+)\s+Å\)", r'(<span class="nowrap">\1&nbsp;Å</span>)', body_html)
    body_html = body_html.replace("CRC/EC/MSI-H", '<span class="nowrap">CRC/EC/MSI-H</span>')

    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>WRN Cys727 Allosteric Inhibition Preprint</title>
<style>{PRINT_CSS}</style>
</head>
<body>
{body_html}
</body>
</html>
"""
    TMP_HTML.write_text(full_html, encoding="utf-8")
    chrome = find_chrome()
    cmd = [
        chrome,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}",
        TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0 or not PDF_PATH.exists():
        raise RuntimeError(f"Chrome PDF build failed ({res.returncode}): {res.stderr[:500]}")
    print(f"[BUILD] Compiled {PDF_PATH.name} ({PDF_PATH.stat().st_size:,} bytes)")
    audit_pdf(PDF_PATH)


if __name__ == "__main__":
    main()
