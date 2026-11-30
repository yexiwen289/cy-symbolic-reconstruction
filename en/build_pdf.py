"""Convert PAPER_*.md into a typeset PDF: pandoc -> docx (OMML equations) -> Word export.

No HTML is involved. Safe to run repeatedly:
    python build_pdf.py PAPER_ZH.md PAPER_ZH.pdf
"""

import os
import os
import re
import subprocess
import sys
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor
from PIL import Image

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"
BODY_FONT_EN = "Times New Roman"
BODY_FONT_CN = "宋体"
HEAD_FONT_EN = "Segoe UI"
HEAD_FONT_CN = "微软雅黑"
MAX_IMG_WIDTH_CM = 15.8


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, capture_output=True, **kw)


def pandoc_bin():
    exe = shutil_which("pandoc")
    if exe:
        return exe
    try:
        import pypandoc
        return pypandoc.get_pandoc_path()
    except Exception:
        pass
    sys.exit("pandoc not found in PATH and pypandoc is unavailable")


def shutil_which(name):
    import shutil

    return shutil.which(name)


def set_fonts(style, latin, east, size=None, bold=None, color=None):
    rpr = style.element.get_or_add_rPr()
    rfonts = rpr.get_or_add_rFonts()
    for attr in ("w:asciiTheme", "w:hAnsiTheme", "w:eastAsiaTheme", "w:cstheme"):
        if rfonts.get(qn(attr)) is not None:
            del rfonts.attrib[qn(attr)]
    rfonts.set(qn("w:ascii"), latin)
    rfonts.set(qn("w:hAnsi"), latin)
    rfonts.set(qn("w:eastAsia"), east)
    rfonts.set(qn("w:cs"), latin)
    if size is not None:
        style.font.size = Pt(size)
    if bold is not None:
        style.font.bold = bold
    if color is not None:
        style.font.color.rgb = RGBColor(*color)


def style_or_none(doc, name):
    try:
        return doc.styles[name]
    except KeyError:
        return None


def make_reference(pandoc):
    ref = BUILD / "reference.docx"
    data = run([pandoc, "--print-default-data-file", "reference.docx"]).stdout
    ref.write_bytes(data)
    doc = Document(str(ref))

    normal = style_or_none(doc, "Normal")
    if normal:
        set_fonts(normal, BODY_FONT_EN, BODY_FONT_CN, size=10.5, color=(0x1B, 0x1D, 0x21))
        pf = normal.paragraph_format
        pf.line_spacing = 1.45
        pf.space_before = Pt(0)
        pf.space_after = Pt(5)
        pf.alignment = WD_ALIGN_PARAGRAPH.LEFT

    for name in ("Body Text", "First Paragraph", "Compact"):
        st = style_or_none(doc, name)
        if st:
            set_fonts(st, BODY_FONT_EN, BODY_FONT_CN, size=10.5)
            st.paragraph_format.line_spacing = 1.45
            st.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT
            if name == "Compact":
                st.paragraph_format.space_after = Pt(0)

    headings = {
        "Heading 1": (15, (0x16, 0x23, 0x3A), 14, 6),
        "Heading 2": (12.5, (0x1D, 0x33, 0x55), 11, 4),
        "Heading 3": (11, (0x2A, 0x3E, 0x5E), 9, 3),
        "Heading 4": (10.5, (0x2A, 0x3E, 0x5E), 8, 3),
    }
    for name, (size, color, before, after) in headings.items():
        st = style_or_none(doc, name)
        if st:
            set_fonts(st, HEAD_FONT_EN, HEAD_FONT_CN, size=size, bold=True, color=color)
            st.paragraph_format.space_before = Pt(before)
            st.paragraph_format.space_after = Pt(after)
            st.paragraph_format.keep_with_next = True
            st.paragraph_format.line_spacing = 1.25

    quote = style_or_none(doc, "Block Text")
    if quote:
        set_fonts(quote, BODY_FONT_EN, BODY_FONT_CN, size=10)
        quote.paragraph_format.left_indent = Cm(0.6)
        quote.paragraph_format.space_before = Pt(4)
        quote.paragraph_format.space_after = Pt(4)
        quote.paragraph_format.line_spacing = 1.35

    caption = style_or_none(doc, "Image Caption") or style_or_none(doc, "Caption")
    if caption:
        set_fonts(caption, BODY_FONT_EN, BODY_FONT_CN, size=9, color=(0x5A, 0x64, 0x72))
        caption.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
        caption.paragraph_format.space_before = Pt(2)
        caption.paragraph_format.space_after = Pt(8)

    code = style_or_none(doc, "Source Code")
    if code:
        set_fonts(code, "Consolas", "Consolas", size=8.5)
        code.paragraph_format.line_spacing = 1.15

    table_style = style_or_none(doc, "Table")
    if table_style:
        set_fonts(table_style, BODY_FONT_EN, BODY_FONT_CN, size=9)
        table_style.paragraph_format.space_before = Pt(1)
        table_style.paragraph_format.space_after = Pt(1)
        table_style.paragraph_format.line_spacing = 1.15

    for section in doc.sections:
        section.page_width = Cm(21.0)
        section.page_height = Cm(29.7)
        section.top_margin = Cm(2.4)
        section.bottom_margin = Cm(2.2)
        section.left_margin = Cm(2.3)
        section.right_margin = Cm(2.3)

    doc.save(str(ref))
    return ref


def prepare_markdown(src: Path) -> Path:
    text = src.read_text(encoding="utf-8")
    text = text.replace("<b>", "**").replace("</b>", "**")
    text = re.sub(r"<br\s*/?>", " ", text)
    text = text.replace("\tildeφ", "φ̃")
    # the build copy lives one level deeper, so its image links need one more parent
    text = text.replace("](paper_images/", "](../paper_images/")
    dst = BUILD / (src.stem + ".build.md")
    dst.write_text(text, encoding="utf-8")
    return dst


def add_table_borders(tbl):
    tblPr = tbl._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        el = OxmlElement(f"w:{edge}")
        el.set(qn("w:val"), "single")
        el.set(qn("w:sz"), "4")
        el.set(qn("w:space"), "0")
        el.set(qn("w:color"), "BFC9D6")
        borders.append(el)
    tblPr.append(borders)

    header = tbl.rows[0]
    for cell in header.cells:
        tcPr = cell._tc.get_or_add_tcPr()
        shd = OxmlElement("w:shd")
        shd.set(qn("w:val"), "clear")
        shd.set(qn("w:color"), "auto")
        shd.set(qn("w:fill"), "EEF2F7")
        tcPr.append(shd)
        for p in cell.paragraphs:
            for r in p.runs:
                r.font.bold = True


def strip_eastasia_hint(doc):
    """Remove the eastAsia hint on runs so Western text is not taken over by SimSun's monospaced Western glyphs."""
    for r in doc.element.body.iter(qn("w:r")):
        rpr = r.find(qn("w:rPr"))
        if rpr is None:
            continue
        rfonts = rpr.find(qn("w:rFonts"))
        if rfonts is not None and rfonts.get(qn("w:hint")) is not None:
            del rfonts.attrib[qn("w:hint")]


def add_page_numbers(doc):
    for section in doc.sections:
        p = section.footer.paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(0)
        run = p.add_run()
        run.font.size = Pt(9)
        run.font.name = BODY_FONT_EN
        run.font.color.rgb = RGBColor(0x66, 0x6E, 0x7A)
        fld = OxmlElement("w:fldSimple")
        fld.set(qn("w:instr"), " PAGE ")
        inner = OxmlElement("w:r")
        t = OxmlElement("w:t")
        t.text = "1"
        inner.append(t)
        fld.append(inner)
        p._p.append(fld)


def postprocess_docx(path: Path):
    doc = Document(str(path))
    for section in doc.sections:
        section.page_width = Cm(21.0)
        section.page_height = Cm(29.7)
        section.top_margin = Cm(2.4)
        section.bottom_margin = Cm(2.2)
        section.left_margin = Cm(2.3)
        section.right_margin = Cm(2.3)

    for shape in doc.inline_shapes:
        ratio = shape.height / shape.width
        shape.width = Cm(MAX_IMG_WIDTH_CM)
        shape.height = int(shape.width * ratio)

    strip_eastasia_hint(doc)

    section = doc.sections[0]
    avail_twips = int(
        (section.page_width - section.left_margin - section.right_margin) / 635
    )
    for tbl in doc.tables:
        add_table_borders(tbl)
        tblPr = tbl._tbl.tblPr
        tblW = tblPr.find(qn("w:tblW"))
        if tblW is None:
            tblW = OxmlElement("w:tblW")
            tblPr.append(tblW)
        tblW.set(qn("w:type"), "pct")
        tblW.set(qn("w:w"), "5000")
        layout = OxmlElement("w:tblLayout")
        layout.set(qn("w:type"), "autofit")
        tblPr.append(layout)

        cols = tbl._tbl.tblGrid.findall(qn("w:gridCol"))
        total = sum(int(c.get(qn("w:w")) or 0) for c in cols) or 1
        widths = [int(int(c.get(qn("w:w")) or 1) * avail_twips / total) for c in cols]
        for col, w in zip(cols, widths):
            col.set(qn("w:w"), str(w))
        for row in tbl.rows:
            for cell, w in zip(row.cells, widths):
                tcW = cell._tc.get_or_add_tcPr().find(qn("w:tcW"))
                if tcW is None:
                    tcW = OxmlElement("w:tcW")
                    cell._tc.get_or_add_tcPr().append(tcW)
                tcW.set(qn("w:type"), "dxa")
                tcW.set(qn("w:w"), str(w))

    add_page_numbers(doc)
    doc.save(str(path))


def export_pdf(docx_path: Path, pdf_path: Path):
    import win32com.client as win32

    word = win32.DispatchEx("Word.Application")
    word.Visible = False
    word.DisplayAlerts = 0
    try:
        doc = word.Documents.Open(str(docx_path), ReadOnly=True)
        doc.ExportAsFixedFormat(
            OutputFileName=str(pdf_path),
            ExportFormat=17,
            OpenAfterExport=False,
            OptimizeFor=0,
            Range=0,
            Item=0,
            IncludeDocProps=True,
            KeepIRM=True,
            CreateBookmarks=1,
            DocStructureTags=True,
            BitmapMissingFonts=True,
            UseISO19005_1=False,
        )
        doc.Close(False)
    finally:
        word.Quit()


def main():
    if len(sys.argv) < 3:
        sys.exit("usage: python build_pdf.py <input.md> <output.pdf>")
    src = (ROOT / sys.argv[1]).resolve()
    pdf = (ROOT / sys.argv[2]).resolve()
    BUILD.mkdir(exist_ok=True)

    pandoc = pandoc_bin()
    ref = make_reference(pandoc)
    md = prepare_markdown(src)
    docx_out = BUILD / (src.stem + ".docx")
    run(
        [
            pandoc,
            str(md),
            "-f",
            "markdown+tex_math_dollars",
            "-t",
            "docx",
            f"--reference-doc={ref}",
            "--resource-path",
            f"{ROOT}{os.pathsep}{BUILD}",
            "-o",
            str(docx_out),
        ],
        cwd=str(BUILD),
    )
    postprocess_docx(docx_out)
    export_pdf(docx_out, pdf)
    print(f"OK {pdf.name} ({pdf.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
