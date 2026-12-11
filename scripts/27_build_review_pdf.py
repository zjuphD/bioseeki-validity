#!/usr/bin/env python3
"""
Build publication-grade v3 peer-review PDFs (Target Venue: Journal of Biomedical Informatics):
1. Main manuscript: manuscript/BioSeeki_Manuscript_Review_v3.pdf
2. Supplementary materials: manuscript/BioSeeki_Supplementary_v3.pdf

Uses pandoc 3.9 (--mathml) + Google Chrome headless --print-to-pdf, with lining
tabular numerals, crisp booktabs tables, balanced pagination (avoiding half-empty
table pages and orphan table trailing rows), and base64-embedded 300-dpi v3 figures.
Does NOT mutate source Markdown files.
"""
import base64
import pathlib
import re
import subprocess

ROOT = pathlib.Path("/Users/lichen/.gemini/antigravity/scratch/bioseeki-validity-paper")
MD_PATH = ROOT / "manuscript/bioseeki_manuscript.md"
SUPP_MD_PATH = ROOT / "manuscript/Supplementary_Materials.md"

MAIN_HTML = ROOT / "manuscript/BioSeeki_Manuscript_Review_v3.html"
MAIN_PDF = ROOT / "manuscript/BioSeeki_Manuscript_Review_v3.pdf"
MAIN_PREVIEW = ROOT / "paper_outputs/pdf_preview_v3"

SUPP_HTML = ROOT / "manuscript/BioSeeki_Supplementary_v3.html"
SUPP_PDF = ROOT / "manuscript/BioSeeki_Supplementary_v3.pdf"
SUPP_PREVIEW = ROOT / "paper_outputs/pdf_preview_supp_v3"

PANDOC = "/Users/lichen/.local/homebrew/bin/pandoc"
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"


def inline_images_base64(html: str, base_dir: pathlib.Path) -> str:
    def repl(m):
        src = m.group(1)
        p = (base_dir / src).resolve()
        if not p.exists():
            raise FileNotFoundError(f"Figure not found: {p}")
        b64 = base64.b64encode(p.read_bytes()).decode("ascii")
        return f'src="data:image/png;base64,{b64}"'
    return re.sub(r'src="([^"]+\.png)"', repl, html)


def make_css(header_left: str, header_right: str) -> str:
    return f"""
@page {{
  size: A4;
  margin: 17mm 15mm 18mm 15mm;
  @top-left {{
    content: "{header_left}";
    font-family: "Helvetica Neue", Arial, sans-serif;
    font-size: 7.3pt;
    color: #556070;
    border-bottom: 0.4pt solid #cbd5e1;
    padding-bottom: 3pt;
    white-space: nowrap;
  }}
  @top-center {{
    content: "";
    border-bottom: 0.4pt solid #cbd5e1;
    padding-bottom: 3pt;
  }}
  @top-right {{
    content: "{header_right}";
    font-family: "Helvetica Neue", Arial, sans-serif;
    font-size: 7.3pt;
    font-style: italic;
    color: #556070;
    border-bottom: 0.4pt solid #cbd5e1;
    padding-bottom: 3pt;
    white-space: nowrap;
  }}
  @bottom-center {{
    content: "Page " counter(page) " of " counter(pages);
    font-family: "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    font-variant-numeric: lining-nums tabular-nums;
    color: #556070;
  }}
}}

@page :first {{
  @top-left {{ content: none; border: none; }}
  @top-center {{ content: none; border: none; }}
  @top-right {{ content: none; border: none; }}
}}

* {{ box-sizing: border-box; }}

body {{
  font-family: "Times New Roman", "STIXGeneral", "Liberation Serif", serif;
  font-variant-numeric: lining-nums tabular-nums;
  font-feature-settings: "lnum" 1, "tnum" 1;
  font-size: 9.8pt;
  line-height: 1.43;
  color: #1a202c;
  margin: 0;
  padding: 0;
  text-align: justify;
  hyphens: auto;
}}

.title-banner {{
  border-top: 3pt solid #163a5f;
  border-bottom: 1pt solid #cbd5e1;
  padding: 8pt 0 7pt 0;
  margin-bottom: 8pt;
  text-align: left;
}}

.journal-tag {{
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 7.5pt;
  font-weight: 700;
  letter-spacing: 0.07em;
  text-transform: uppercase;
  color: #1d4e89;
  margin-bottom: 3.5pt;
}}

h1.paper-title {{
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 15.0pt;
  line-height: 1.22;
  font-weight: 700;
  color: #0f2744;
  margin: 0 0 5pt 0;
  text-align: left;
}}

.authors-line {{
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 8.9pt;
  color: #334155;
  margin: 0 0 2.5pt 0;
}}

.meta-line {{
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 8.0pt;
  color: #64748b;
  margin: 0;
}}

h2 {{
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 11.3pt;
  font-weight: 700;
  color: #163a5f;
  border-bottom: 0.8pt solid #cbd5e1;
  padding-bottom: 2.2pt;
  margin: 12pt 0 5pt 0;
  page-break-after: avoid;
  break-after: avoid;
  text-align: left;
}}

h3 {{
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 9.9pt;
  font-weight: 700;
  color: #1e3a5f;
  margin: 9pt 0 3.5pt 0;
  page-break-after: avoid;
  break-after: avoid;
  text-align: left;
}}

h4 {{
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 9.1pt;
  font-weight: 700;
  color: #2c4a6e;
  margin: 6pt 0 2pt 0;
  page-break-after: avoid;
  break-after: avoid;
  text-align: left;
}}

p {{
  margin: 0 0 5.8pt 0;
  orphans: 3;
  widows: 3;
}}

.abstract-box {{
  background: #f8fafc;
  border-left: 3pt solid #1d4e89;
  padding: 6.5pt 9.5pt 4.5pt 9.5pt;
  margin: 5pt 0 8.5pt 0;
  font-size: 8.85pt;
  line-height: 1.36;
  break-inside: avoid;
  page-break-inside: avoid;
}}

.abstract-box p {{ margin: 0 0 3.8pt 0; }}
.abstract-box h2 {{
  margin-top: 0;
  border-bottom: none;
  font-size: 10.1pt;
  padding-bottom: 0;
  margin-bottom: 3pt;
}}

ul, ol {{ margin: 2.5pt 0 6pt 0; padding-left: 16pt; }}
li {{ margin-bottom: 2.4pt; }}

code {{
  font-family: "Menlo", "SF Mono", "Courier New", monospace;
  font-size: 7.8pt;
  background: #f1f5f9;
  color: #0f172a;
  padding: 0.35pt 2pt;
  border-radius: 2pt;
}}

hr {{ border: none; border-top: 0.6pt solid #e2e8f0; margin: 8pt 0; }}

/* Booktabs Academic Tables */
p.table-caption {{
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 8.2pt;
  line-height: 1.33;
  color: #1e293b;
  margin: 9pt 0 3.5pt 0;
  text-align: left;
  page-break-after: avoid;
  break-after: avoid;
}}

table {{
  width: 100%;
  border-collapse: collapse;
  margin: 0 0 8.5pt 0;
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-variant-numeric: lining-nums tabular-nums;
  font-size: 7.55pt;
  line-height: 1.28;
  text-align: left;
  border-top: 1.3pt solid #0f2744;
  border-bottom: 1.3pt solid #0f2744;
  table-layout: auto;
}}

table.table-compact {{
  font-size: 7.15pt;
  line-height: 1.24;
}}

table.table-keep {{
  break-inside: avoid;
  page-break-inside: avoid;
}}

thead {{ display: table-header-group; }}

th {{
  background: #f1f5f9;
  color: #0f2744;
  font-weight: 700;
  padding: 3.4pt 3.2pt;
  border-bottom: 0.8pt solid #475569;
  vertical-align: bottom;
}}

td {{
  padding: 2.9pt 3.2pt;
  border-bottom: 0.35pt solid #e2e8f0;
  vertical-align: top;
}}

td:first-child {{
  white-space: nowrap;
}}

table.allow-wrap td:first-child {{
  white-space: normal;
}}

tr {{ break-inside: avoid; page-break-inside: avoid; }}
tbody tr:nth-child(even) {{ background: #f8fafc; }}
table code {{ font-size: 6.7pt; padding: 0 1.2pt; background: transparent; }}

/* Nature / FGCS table-specific editorial polish */
table.table-t1 {{ table-layout: fixed; }}
table.table-t1 th:nth-child(1), table.table-t1 td:nth-child(1) {{ width: 18%; overflow-wrap: anywhere; }}
table.table-t1 th:nth-child(2), table.table-t1 td:nth-child(2) {{ width: 11%; }}
table.table-t1 th:nth-child(3), table.table-t1 td:nth-child(3) {{ width: 20%; }}
table.table-t1 th:nth-child(4), table.table-t1 td:nth-child(4) {{ width: 19%; }}
table.table-t1 th:nth-child(5), table.table-t1 td:nth-child(5) {{ width: 19%; }}
table.table-t1 th:nth-child(6), table.table-t1 td:nth-child(6) {{ width: 13%; }}
table.table-t1 tbody tr:last-child,
table.table-t4 tbody tr:last-child,
table.table-t5 tbody tr:last-child {{
  background: #f0f9ff !important;
  border-top: 0.85pt solid #64748b;
}}
table.table-t4 td:first-child {{ width: 16.5%; white-space: normal; }}
table.table-t5 td:nth-child(1) {{ width: 10%; white-space: nowrap; }}
table.table-t5 td:nth-child(2) {{ width: 7.5%; white-space: nowrap; }}
table.table-t5 td:nth-child(3) {{ width: 19.5%; }}
table.table-t5 tbody tr:nth-child(3) td,
table.table-t5 tbody tr:nth-child(6) td {{
  border-bottom: 0.7pt solid #94a3b8;
}}

.supp-block {{
  break-inside: avoid;
  page-break-inside: avoid;
}}

/* Figures */
figure {{
  margin: 8pt 0 9.5pt 0;
  padding: 5pt 6pt 6pt 6pt;
  background: #ffffff;
  border: 0.6pt solid #dbe4ee;
  border-radius: 3pt;
  break-inside: avoid;
  page-break-inside: avoid;
  text-align: center;
}}

figure img {{
  max-width: 100%;
  max-height: 186mm;
  height: auto;
  display: block;
  margin: 0 auto 4.5pt auto;
}}

figcaption {{
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 7.95pt;
  line-height: 1.34;
  color: #334155;
  text-align: justify;
  padding-top: 3pt;
  border-top: 0.4pt solid #e2e8f0;
}}

/* References section */
.references-section p {{
  font-size: 7.75pt;
  line-height: 1.21;
  padding-left: 16pt;
  text-indent: -16pt;
  margin-bottom: 1.4pt;
  text-align: left;
  break-inside: avoid;
}}

math {{
  font-family: "STIX Two Math", "STIXGeneral", "Cambria Math", "Times New Roman", serif;
  font-size: 101%;
}}
"""


def render_pdf(html_path: pathlib.Path, pdf_path: pathlib.Path, preview_dir: pathlib.Path | None):
    subprocess.run(
        [
            CHROME,
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            "--no-pdf-header-footer",
            f"--print-to-pdf={pdf_path}",
            html_path.as_uri(),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
    )
    if preview_dir is not None:
        preview_dir.mkdir(parents=True, exist_ok=True)
        for old in preview_dir.glob("page-*.png"):
            old.unlink()
        subprocess.run(
            ["/Users/lichen/.local/homebrew/bin/pdftoppm", "-png", "-r", "120", str(pdf_path), str(preview_dir / "page")],
            check=True,
        )
    info = subprocess.run(
        ["/Users/lichen/.local/homebrew/bin/pdfinfo", str(pdf_path)],
        text=True,
        capture_output=True,
        check=True,
    ).stdout
    m_pg = re.search(r"Pages:\s+(\d+)", info)
    n_pages = int(m_pg.group(1)) if m_pg else 0
    print(f"Built PDF: {pdf_path} ({pdf_path.stat().st_size / 1024 / 1024:.2f} MB, {n_pages} pages)")
    for line in info.splitlines():
        if any(line.startswith(k) for k in ("Pages:", "Page size:", "File size:")):
            print(" ", line)


def build_main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body_md = re.sub(
        r"^# BioSeeki:.*?\n+\*\*Running Title:\*\*.*?\n+---\s*\n+",
        "",
        md_text,
        count=1,
        flags=re.S,
    )
    body_md = re.sub(r"(:)\n([-*] |\d+\. )", r"\1\n\n\2", body_md)

    proc = subprocess.run(
        [
            PANDOC,
            "--from=markdown+tex_math_dollars+pipe_tables+implicit_figures+lists_without_preceding_blankline+strikeout+superscript+subscript",
            "--to=html5",
            "--mathml",
        ],
        input=body_md,
        text=True,
        capture_output=True,
        check=True,
    )
    body_html = proc.stdout

    body_html = re.sub(
        r'(<h2 id="abstract">Abstract</h2>.*?)(<hr\s*/>)',
        r'<div class="abstract-box">\1</div>',
        body_html,
        count=1,
        flags=re.S,
    )
    body_html = re.sub(
        r"<p>(<strong>Table \d+\.</strong>.*?)</p>",
        r'<p class="table-caption">\1</p>',
        body_html,
        flags=re.S,
    )

    # Strip Pandoc auto-generated colgroup width hints so our exact CSS rules control column proportions
    body_html = re.sub(r"<colgroup>.*?</colgroup>", "", body_html, flags=re.S)

    table_idx = [0]
    def tag_table(m):
        table_idx[0] += 1
        # 1: Table 1 (Related Work), 2: Table 2, 3: Table 3, 4: Table 4, 5: Table 5
        if table_idx[0] == 1:
            return '<table class="table-compact allow-wrap table-t1">'
        if table_idx[0] in (2, 3):
            return '<table class="table-compact allow-wrap table-keep">'
        if table_idx[0] == 4:
            return '<table class="table-compact table-keep table-t4">'
        if table_idx[0] == 5:
            return '<table class="table-compact table-keep table-t5">'
        return '<table class="table-compact">'
    body_html = re.sub(r"<table\b[^>]*>", tag_table, body_html)

    body_html = re.sub(
        r'(<h2 id="references">References</h2>.*)$',
        r'<div class="references-section">\1</div>',
        body_html,
        count=1,
        flags=re.S,
    )
    body_html = re.sub(r"<hr\s*/>\s*(?=<h2|<div class=\"references-section\">)", "", body_html)
    body_html = inline_images_base64(body_html, MD_PATH.parent)

    css = make_css(
        "BioSeeki: Validity-Aware Compilation of Bioinformatics Workflows",
        "Revised Manuscript (v3)",
    )
    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>BioSeeki: Validity-Aware Compilation and Oracle-Free Verification of Bioinformatics Workflows</title>
<style>
{css}
</style>
</head>
<body>
<div class="title-banner">
  <div class="journal-tag">Original Research Article · Target Venue: Future Generation Computer Systems (Revised Draft v3)</div>
  <h1 class="paper-title">BioSeeki: Validity-Aware Compilation and Oracle-Free Verification of Bioinformatics Workflows</h1>
  <p class="authors-line"><strong>Chen Li</strong> · College of Animal Sciences, Zhejiang University, Hangzhou, China · <code>lichenphd@zju.edu.cn</code></p>
  <p class="meta-line"><strong>Running Title:</strong> Validity-Aware Compilation of Bioinformatics Workflows &nbsp;|&nbsp; <strong>Code:</strong> <code>https://github.com/zjuphD/bioseeki-validity</code> &nbsp;|&nbsp; <strong>Date:</strong> December 2026</p>
</div>
{body_html}
</body>
</html>
"""
    MAIN_HTML.write_text(full_html, encoding="utf-8")
    render_pdf(MAIN_HTML, MAIN_PDF, MAIN_PREVIEW)

    # Build classic minimalist academic preprint PDF specifically for bioRxiv
    # (white background, 26mm Page-1 top margin for bioRxiv DOI header, no banner bar,
    # no shaded abstract box, no grey inline code pills, no figure borders, pure booktabs tables)
    biorxiv_override_css = """
@page {
  size: A4;
  margin: 22mm 20mm 21mm 20mm;
  @top-left { content: none; border: none; }
  @top-center { content: none; border: none; }
  @top-right { content: none; border: none; }
  @bottom-center {
    content: counter(page);
    font-family: "Helvetica Neue", Arial, sans-serif;
    font-size: 8.5pt;
    color: #4b5563;
  }
}
@page :first {
  margin-top: 27mm;
}
body {
  font-family: "Times New Roman", "STIXGeneral", "Liberation Serif", serif;
  font-size: 10.0pt;
  line-height: 1.46;
  color: #111827;
}
.title-banner {
  border-top: none;
  border-bottom: 0.6pt solid #d1d5db;
  padding: 0 0 9pt 0;
  margin-bottom: 11pt;
}
h1.paper-title {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 15.5pt;
  line-height: 1.24;
  font-weight: 700;
  color: #111827;
  margin: 0 0 8pt 0;
}
.biorxiv-authors {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 9.8pt;
  color: #111827;
  margin: 0 0 4pt 0;
}
.biorxiv-affil {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 8.8pt;
  color: #374151;
  line-height: 1.4;
  margin: 0 0 2pt 0;
}
.biorxiv-corr {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 8.5pt;
  color: #4b5563;
  line-height: 1.4;
  margin: 3pt 0 0 0;
}
h2 {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 11.4pt;
  font-weight: 700;
  color: #111827;
  border-bottom: none;
  padding-bottom: 0;
  margin: 13pt 0 5pt 0;
}
h3 {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 10.0pt;
  font-weight: 700;
  color: #111827;
  margin: 9pt 0 3.5pt 0;
}
h4 {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 9.4pt;
  font-weight: 700;
  color: #1f2937;
  margin: 6.5pt 0 2pt 0;
}
.abstract-box {
  background: transparent;
  border-left: none;
  padding: 0;
  margin: 0 0 10pt 0;
  font-size: 9.7pt;
  line-height: 1.45;
}
.abstract-box h2 {
  font-size: 11.4pt;
  margin: 0 0 4.5pt 0;
  color: #111827;
}
code {
  font-family: "Menlo", "SF Mono", "Courier New", monospace;
  font-size: 8.4pt;
  background: transparent;
  color: #111827;
  padding: 0;
  border-radius: 0;
}
figure {
  border: none;
  background: transparent;
  padding: 2pt 0 4pt 0;
  margin: 9pt 0 11pt 0;
}
figcaption {
  color: #1f2937;
  font-size: 8.4pt;
  line-height: 1.38;
}
table {
  border-top: 1.2pt solid #111827;
  border-bottom: 1.2pt solid #111827;
}
th {
  background: #ffffff;
  color: #111827;
  border-bottom: 0.75pt solid #111827;
}
tbody tr:nth-child(even) { background: #ffffff; }
td { border-bottom: 0.35pt solid #e5e7eb; }
table.table-t1 tbody tr:last-child,
table.table-t4 tbody tr:last-child,
table.table-t5 tbody tr:last-child {
  background: #f8fafc !important;
  border-top: 0.75pt solid #6b7280;
}
"""
    biorxiv_banner = """<div class="title-banner">
  <h1 class="paper-title">BioSeeki: Validity-Aware Compilation and Oracle-Free Verification of Bioinformatics Workflows</h1>
  <p class="biorxiv-authors"><strong>Chen Li</strong><sup>1,*</sup></p>
  <p class="biorxiv-affil"><sup>1</sup>College of Animal Sciences, Zhejiang University, Hangzhou, China</p>
  <p class="biorxiv-corr"><sup>*</sup>Correspondence: lichenphd@zju.edu.cn &nbsp;&middot;&nbsp; Code &amp; Data: https://github.com/zjuphD/bioseeki-validity</p>
</div>"""
    preprint_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>BioSeeki: Validity-Aware Compilation and Oracle-Free Verification of Bioinformatics Workflows</title>
<style>
{css}
{biorxiv_override_css}
</style>
</head>
<body>
{biorxiv_banner}
{body_html}
</body>
</html>
"""
    BIORXIV_HTML = ROOT / "manuscript/BioSeeki_bioRxiv_Preprint.html"
    BIORXIV_PDF = ROOT / "manuscript/BioSeeki_bioRxiv_Preprint.pdf"
    BIORXIV_PREVIEW = ROOT / "paper_outputs/pdf_preview_biorxiv"
    BIORXIV_HTML.write_text(preprint_html, encoding="utf-8")
    render_pdf(BIORXIV_HTML, BIORXIV_PDF, BIORXIV_PREVIEW)


def build_supplementary():
    md_text = SUPP_MD_PATH.read_text(encoding="utf-8")
    body_md = re.sub(
        r"^# Supplementary Materials\s*\n+\*\*Manuscript:\*\*.*?\*\*Code & Data Repository:\*\*[^\n]*\n+",
        "",
        md_text,
        count=1,
        flags=re.S,
    )
    body_md = re.sub(r"(:)\n([-*] |\d+\. )", r"\1\n\n\2", body_md)

    proc = subprocess.run(
        [
            PANDOC,
            "--from=markdown+tex_math_dollars+pipe_tables+lists_without_preceding_blankline+strikeout+superscript+subscript",
            "--to=html5",
            "--mathml",
        ],
        input=body_md,
        text=True,
        capture_output=True,
        check=True,
    )
    body_html = proc.stdout
    body_html = re.sub(r"<colgroup>.*?</colgroup>", "", body_html, flags=re.S)
    body_html = re.sub(r"<table\b[^>]*>", '<table class="table-compact allow-wrap">', body_html)
    # Keep short sub-sections (S2B, S3B, S5B, Table S6, S7A) intact so single trailing rows are never orphaned across page breaks
    for hid in ("s2b.", "s3b.", "s5b.", "table-s6.", "s7a."):
        body_html = re.sub(
            rf'(<h[23]\s+id="{re.escape(hid)}[^"]*">.*?</table>)',
            lambda m: '<div class="supp-block">' + m.group(1).replace('<table class="table-compact allow-wrap">', '<table class="table-compact allow-wrap table-keep">', 1) + '</div>',
            body_html,
            count=1,
            flags=re.S,
        )
    body_html = re.sub(r"<hr\s*/>\s*(?=<h2)", "", body_html)

    css = make_css(
        "BioSeeki — Supplementary Materials",
        "",
    )
    supp_minimalist_css = """
@page {
  size: A4;
  margin: 20mm 18mm 20mm 18mm;
  @top-left { content: none; border: none; }
  @top-center { content: none; border: none; }
  @top-right { content: none; border: none; }
  @bottom-center {
    content: "S" counter(page);
    font-family: "Helvetica Neue", Arial, sans-serif;
    font-size: 8.5pt;
    color: #4b5563;
  }
}
body {
  font-family: "Times New Roman", "STIXGeneral", "Liberation Serif", serif;
  font-size: 9.6pt;
  line-height: 1.42;
  color: #111827;
}
.title-banner {
  border-top: none;
  border-bottom: 0.6pt solid #d1d5db;
  padding: 0 0 8pt 0;
  margin-bottom: 10pt;
}
h1.paper-title {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 14.0pt;
  line-height: 1.24;
  font-weight: 700;
  color: #111827;
  margin: 0 0 6pt 0;
}
.biorxiv-authors {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 9.4pt;
  color: #111827;
  margin: 0 0 3pt 0;
}
.biorxiv-affil {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 8.6pt;
  color: #374151;
  margin: 0 0 2pt 0;
}
.biorxiv-corr {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 8.3pt;
  color: #4b5563;
  margin: 2pt 0 0 0;
}
h2 {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 10.8pt;
  font-weight: 700;
  color: #111827;
  border-bottom: none;
  padding-bottom: 0;
  margin: 12pt 0 4.5pt 0;
}
h3 {
  font-family: "Helvetica Neue", Arial, sans-serif;
  font-size: 9.6pt;
  font-weight: 700;
  color: #111827;
  margin: 8.5pt 0 3pt 0;
}
code {
  font-family: "Menlo", "SF Mono", "Courier New", monospace;
  font-size: 8.0pt;
  background: transparent;
  color: #111827;
  padding: 0;
  border-radius: 0;
}
table {
  border-top: 1.2pt solid #111827;
  border-bottom: 1.2pt solid #111827;
}
th {
  background: #ffffff;
  color: #111827;
  border-bottom: 0.75pt solid #111827;
}
tbody tr:nth-child(even) { background: #ffffff; }
td { border-bottom: 0.35pt solid #e5e7eb; }
"""
    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>Supplementary Materials — BioSeeki</title>
<style>
{css}
{supp_minimalist_css}
</style>
</head>
<body>
<div class="title-banner">
  <h1 class="paper-title">Supplementary Materials: BioSeeki — Validity-Aware Compilation and Oracle-Free Verification of Bioinformatics Workflows</h1>
  <p class="biorxiv-authors"><strong>Chen Li</strong><sup>1,*</sup></p>
  <p class="biorxiv-affil"><sup>1</sup>College of Animal Sciences, Zhejiang University, Hangzhou, China</p>
  <p class="biorxiv-corr"><sup>*</sup>Correspondence: lichenphd@zju.edu.cn &nbsp;&middot;&nbsp; Code &amp; Data: https://github.com/zjuphD/bioseeki-validity</p>
</div>
{body_html}
</body>
</html>
"""
    SUPP_HTML.write_text(full_html, encoding="utf-8")
    render_pdf(SUPP_HTML, SUPP_PDF, SUPP_PREVIEW)


if __name__ == "__main__":
    build_main()
    build_supplementary()
