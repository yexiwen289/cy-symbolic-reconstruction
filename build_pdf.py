#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""纯文字版 PDF 生成器：Markdown -> reportlab 直接排版 -> PDF。

不使用 HTML，不经过任何 HTML 中转。所有文字（含中文与公式）均以
reportlab 文本对象直接绘制：中文用内置 CID 字体 STSong-Light，
公式用 DejaVu Sans 字体以 Unicode 数学符号直接书写（可选中、可检索）。
输出：PAPER_zh.pdf / PAPER_en.pdf（放在仓库根目录，即最终交付位置）。
"""
import os, re, sys
from xml.sax.saxutils import escape as xml_escape

from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase.cidfonts import UnicodeCIDFont
from reportlab.platypus import (BaseDocTemplate, PageTemplate, Frame, Paragraph,
                                Spacer, Table, TableStyle, KeepTogether, HRFlowable)

BASE = os.path.dirname(os.path.abspath(__file__))
CN = "STSong-Light"
EN = "Helvetica"
EN_B = "Helvetica-Bold"
DEJAVU = "DejaVuSans"
DEJAVU_B = "DejaVuSans-Bold"

# ---------- 字体注册 ----------
pdfmetrics.registerFont(UnicodeCIDFont(CN))
for name, path in ((DEJAVU, "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"),
                   (DEJAVU_B, "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf")):
    pdfmetrics.registerFont(TTFont(name, path))

# ---------- LaTeX -> Unicode 文本（公式以文字呈现） ----------
SYM = {
    "Pi": "Π", "Gamma": "Γ", "Delta": "Δ", "Omega": "Ω", "Theta": "Θ",
    "alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "epsilon": "ε",
    "zeta": "ζ", "eta": "η", "theta": "θ", "iota": "ι", "kappa": "κ",
    "lambda": "λ", "mu": "μ", "nu": "ν", "xi": "ξ", "rho": "ρ", "sigma": "σ",
    "tau": "τ", "upsilon": "υ", "phi": "φ", "chi": "χ", "psi": "ψ", "omega": "ω",
    "infty": "∞", "partial": "∂", "nabla": "∇", "ell": "ℓ", "hbar": "ℏ",
    "cdot": "·", "times": "×", "div": "÷", "pm": "±", "mp": "∓",
    "le": "≤", "ge": "≥", "ne": "≠", "approx": "≈", "sim": "∼", "equiv": "≡",
    "cong": "≅", "propto": "∝", "ll": "≪", "gg": "≫",
    "subset": "⊂", "supset": "⊃", "subseteq": "⊆", "supseteq": "⊇",
    "in": "∈", "notin": "∉", "ni": "∋", "cup": "∪", "cap": "∩",
    "emptyset": "∅", "varnothing": "∅", "forall": "∀", "exists": "∃",
    "neg": "¬", "land": "∧", "lor": "∨", "oplus": "⊕", "otimes": "⊗",
    "sum": "Σ", "prod": "Π", "int": "∫", "oint": "∮", "sqrt": "√",
    "to": "→", "rightarrow": "→", "leftarrow": "←", "leftrightarrow": "↔",
    "mapsto": "↦", "Rightarrow": "⇒", "Leftarrow": "⇐", "Leftrightarrow": "⇔",
    "Longleftrightarrow": "⟺", "Longrightarrow": "⟹", "uparrow": "↑", "downarrow": "↓",
    "ldots": "…", "dots": "…", "cdots": "⋯", "vdots": "⋮", "ddots": "⋱",
    "angle": "∠", "perp": "⊥", "parallel": "∥", "mid": "∣", "star": "⋆",
    "bullet": "•", "circ": "∘", "dagger": "†", "square": "□", "blacksquare": "■",
    "bigoplus": "⨁", "bigotimes": "⨂", "bigcup": "⋃", "bigcap": "⋂",
    "prime": "′", "degree": "°", "aleph": "ℵ", "Re": "ℜ", "Im": "ℑ",
    "log": "log", "ln": "ln", "exp": "exp", "ker": "ker", "gcd": "gcd",
    "det": "det", "dim": "dim", "min": "min", "max": "max", "Hom": "Hom",
    "text": "", "textrm": "", "mathrm": "", "mathbf": "", "mathit": "",
    "mathbb": "", "mathcal": "", "textstyle": "", "displaystyle": "",
    "bigl": "", "bigr": "", "Bigl": "", "Bigr": "", "big": "", "Big": "",
    "left": "", "right": "", "quad": "  ", "qquad": "    ", " ": " ",
    "iff": "⟺", "Longleftrightarrow": "⟺", "varphi": "φ", "setminus": "\\",
    "bmod": "mod", "ast": "⋆", "star": "⋆", "mid": "∣",
}
BB = {"Z": "ℤ", "Q": "ℚ", "R": "ℝ", "C": "ℂ", "N": "ℕ", "P": "ℙ", "F": "𝔽"}


def _group(s, i):
    """从 s[i]=='{' 起读取平衡花括号组，返回 (内容, 新位置)。"""
    assert s[i] == "{"
    depth, j = 0, i
    while j < len(s):
        if s[j] == "{":
            depth += 1
        elif s[j] == "}":
            depth -= 1
            if depth == 0:
                return s[i + 1:j], j + 1
        j += 1
    return s[i + 1:], len(s)


def tex2text(tex):
    """把 LaTeX 数学片段转成 Unicode 文字，上下标用 reportlab 标签。"""
    s = tex.strip()
    out, i = [], 0
    while i < len(s):
        c = s[i]
        if c == "\\":
            j = i + 1
            while j < len(s) and s[j].isalpha():
                j += 1
            cmd = s[i + 1:j]
            if cmd in ("frac", "dfrac", "tfrac"):
                a, i = _group(s, j)
                b, i = _group(s, i)
                out.append("(" + tex2text(a) + ")/(" + tex2text(b) + ")")
            elif cmd == "binom":
                a, i = _group(s, j)
                b, i = _group(s, i)
                out.append("C(" + tex2text(a) + "," + tex2text(b) + ")")
            elif cmd == "underbrace":
                a, i = _group(s, j)
                out.append(tex2text(a))
            elif cmd == "mathbb":
                a, i = _group(s, j)
                out.append(BB.get(a.strip(), a))
            elif cmd in ("text", "textrm", "mathrm", "mathbf", "mathit", "mathcal"):
                if j < len(s) and s[j] == "{":
                    a, i = _group(s, j)
                else:
                    a, i = s[j:j + 1], j + 1
                # 中文文本用中文字体包裹，保证正确绘制
                if re.search(r"[\u4e00-\u9fff]", a):
                    out.append('<font name="%s">%s</font>' % (CN, xml_escape(a)))
                else:
                    out.append(xml_escape(a))
            elif cmd in ("quad", "qquad"):
                out.append(SYM.get(cmd, " "))
                i = j
            elif cmd == "%":
                out.append("%"); i = j
            elif cmd in SYM:
                out.append(SYM[cmd]); i = j
            elif cmd == "" :  # 反斜杠后非字母（如 \{ 或 \,）
                ch = s[j] if j < len(s) else ""
                # LaTeX 细空格命令：\, \; \: \! 
                out.append(" " if ch in (",", ";", ":") else ("" if ch == "!" else xml_escape(ch)))
                i = j + 1
            else:
                out.append(cmd); i = j
        elif c in "^_":
            tag = "super" if c == "^" else "sub"
            i += 1
            if i < len(s) and s[i] == "{":
                g, i = _group(s, i)
            elif i < len(s) and s[i] == "\\":
                k = i + 1
                while k < len(s) and s[k].isalpha():
                    k += 1
                g, i = SYM.get(s[i + 1:k], s[i + 1:k]), k
            else:
                g, i = s[i], i + 1
            out.append("<%s>%s</%s>" % (tag, tex2text(g), tag))
        elif c == "{":
            g, i = _group(s, i)
            out.append(tex2text(g))
        elif c in "}$":
            i += 1
        else:
            # 裸 < > & 必须转义，否则 reportlab 段落解析会异常
            out.append(xml_escape(c))
            i += 1
    return "".join(out)


# ---------- Markdown 行内 -> reportlab 标记 ----------
INLINE_MATH = re.compile(r"(?<!\$)\$([^$\n]+?)\$(?!\$)")


_LATIN_EXT = re.compile(r"[A-Za-z\u00c0-\u024f]*[\u00c0-\u024f][A-Za-z\u00c0-\u024f]*")


def inline(text):
    parts, pos = [], 0
    for m in INLINE_MATH.finditer(text):
        parts.append(("t", text[pos:m.start()]))
        parts.append(("m", m.group(1)))
        pos = m.end()
    parts.append(("t", text[pos:]))
    out = []
    for kind, val in parts:
        if kind == "m":
            out.append('<font name="%s">%s</font>' % (DEJAVU, tex2text(val)))
        else:
            # 含拉丁扩展字符的词用 DejaVu 包裹，避免 CJK 字体宽度异常导致断行
            slots = []
            def _hold(mm):
                slots.append('<font name="%s">%s</font>' % (DEJAVU, xml_escape(mm.group(0))))
                return "\x01L%d\x01" % (len(slots) - 1)
            val = _LATIN_EXT.sub(_hold, val)
            v = xml_escape(val)
            v = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", v)
            v = re.sub(r"`([^`]+?)`", r'<font name="%s">\1</font>' % DEJAVU, v)
            v = re.sub(r"\x01L(\d+)\x01", lambda mm: slots[int(mm.group(1))], v)
            out.append(v)
    return "".join(out)


# ---------- 样式 ----------
def make_styles():
    common = dict(wordWrap="CJK", splitLongWords=1)
    return {
        "title": ParagraphStyle("title", fontName=CN, fontSize=19, leading=26,
                                alignment=TA_CENTER, spaceAfter=18, **common),
        "h2": ParagraphStyle("h2", fontName=CN, fontSize=14, leading=20,
                             spaceBefore=16, spaceAfter=7, **common),
        "h3": ParagraphStyle("h3", fontName=CN, fontSize=11.5, leading=17,
                             spaceBefore=11, spaceAfter=5, **common),
        "body": ParagraphStyle("body", fontName=CN, fontSize=10.2, leading=16.5,
                               alignment=TA_JUSTIFY, firstLineIndent=20,
                               spaceAfter=5, **common),
        "body0": ParagraphStyle("body0", fontName=CN, fontSize=10.2, leading=16.5,
                                alignment=TA_JUSTIFY, spaceAfter=5, **common),
        "math": ParagraphStyle("math", fontName=DEJAVU, fontSize=10.5, leading=17,
                               alignment=TA_CENTER, spaceBefore=4, spaceAfter=8, **common),
        "cell": ParagraphStyle("cell", fontName=CN, fontSize=8.8, leading=13, **common),
        "cellh": ParagraphStyle("cellh", fontName=CN, fontSize=9, leading=13,
                                alignment=TA_CENTER, **common),
        "code": ParagraphStyle("code", fontName=DEJAVU, fontSize=8.2, leading=11.5,
                               backColor=None, **common),
        "quote": ParagraphStyle("quote", fontName=CN, fontSize=10, leading=16,
                                leftIndent=22, textColor="#444444", **common),
        "bullet": ParagraphStyle("bullet", fontName=CN, fontSize=10.2, leading=16.5,
                                 leftIndent=18, firstLineIndent=-10, spaceAfter=3, **common),
    }


# ---------- Markdown -> flowables ----------
def parse_md(md_text, styles):
    lines = md_text.split("\n")
    story, i, n = [], 0, len(lines)
    while i < n:
        raw = lines[i]
        line = raw.strip()

        if not line:
            i += 1; continue

        # 块公式 $$
        if line.startswith("$$"):
            if line == "$$":
                i += 1
                buf = []
                while i < n and lines[i].strip() != "$$":
                    buf.append(lines[i]); i += 1
                i += 1
            else:
                buf = [line[2:].rstrip("$")]
                i += 1
            tex = "\n".join(buf)
            story.append(Paragraph('<font name="%s">%s</font>' % (DEJAVU, tex2text(tex)), styles["math"]))
            continue

        # 代码块
        if line.startswith("```"):
            i += 1
            buf = []
            while i < n and not lines[i].strip().startswith("```"):
                buf.append(lines[i].replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))
                i += 1
            i += 1
            story.append(Spacer(1, 3))
            story.append(Paragraph("<br/>".join(buf), styles["code"]))
            story.append(Spacer(1, 6))
            continue

        # 表格
        if line.startswith("|"):
            tbl = []
            while i < n and lines[i].strip().startswith("|"):
                tbl.append(lines[i].strip()); i += 1
            rows = []
            for r, rowstr in enumerate(tbl):
                cells = [c.strip() for c in rowstr.strip("|").split("|")]
                if all(re.fullmatch(r":?-{2,}:?", c) for c in cells):
                    continue
                st = styles["cellh"] if r == 0 else styles["cell"]
                rows.append([Paragraph(inline(c), st) for c in cells])
            if rows:
                t = Table(rows, hAlign="CENTER", repeatRows=1)
                t.setStyle(TableStyle([
                    ("GRID", (0, 0), (-1, -1), 0.5, "#888888"),
                    ("BACKGROUND", (0, 0), (-1, 0), "#EFEFEF"),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("TOPPADDING", (0, 0), (-1, -1), 4),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
                    ("LEFTPADDING", (0, 0), (-1, -1), 5),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 5),
                ]))
                story.append(t)
                story.append(Spacer(1, 7))
            continue

        # 标题
        m = re.match(r"^(#{1,3})\s+(.*)$", line)
        if m:
            lvl = len(m.group(1))
            st = styles["title"] if lvl == 1 else (styles["h2"] if lvl == 2 else styles["h3"])
            story.append(Paragraph(inline(m.group(2)), st))
            i += 1
            continue

        # 分隔线
        if re.fullmatch(r"-{3,}", line):
            story.append(HRFlowable(width="80%", thickness=0.6, color="#999999",
                                    spaceBefore=6, spaceAfter=8, hAlign="CENTER"))
            i += 1
            continue

        # 引用
        if line.startswith(">"):
            story.append(Paragraph(inline(line.lstrip("> ")), styles["quote"]))
            i += 1
            continue

        # 列表项
        m = re.match(r"^[-*]\s+(.*)$", line)
        if m:
            story.append(Paragraph("• " + inline(m.group(1)), styles["bullet"]))
            i += 1
            continue
        m = re.match(r"^\d+\.\s+(.*)$", line)
        if m:
            story.append(Paragraph(inline(m.group(1)), styles["bullet"]))
            i += 1
            continue

        # 普通段落：合并续行（直到遇到下一个空行或结构行）
        buf = [line]
        i += 1
        while i < n:
            nxt = lines[i].strip()
            if (not nxt or nxt.startswith(("#", "$$", "```", "|", ">", "-"))
                    or re.match(r"^\d+\.\s", nxt)):
                break
            buf.append(nxt)
            i += 1
        text = " ".join(buf)
        # 判断首段（标题后第一段、关键词行）不加首行缩进
        st = styles["body0"] if text.startswith("**") else styles["body"]
        story.append(Paragraph(inline(text), st))
    return story


# ---------- 文档模板 ----------
def build(lang):
    src = os.path.join(BASE, lang, "PAPER.md")
    out = os.path.join(BASE, "PAPER_%s.pdf" % lang)
    md = open(src, encoding="utf-8").read()
    styles = make_styles()
    story = parse_md(md, styles)

    def footer(canv, doc):
        canv.saveState()
        canv.setFont(EN, 8)
        canv.setFillColor("#777777")
        canv.drawCentredString(A4[0] / 2, 1.05 * cm, str(canv.getPageNumber()))
        canv.restoreState()

    doc = BaseDocTemplate(out, pagesize=A4,
                          leftMargin=2.2 * cm, rightMargin=2.2 * cm,
                          topMargin=2.0 * cm, bottomMargin=1.9 * cm,
                          title="PAPER_%s" % lang, author="")
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="all", frames=[frame], onPage=footer)])
    doc.build(story)
    print("已生成", out, "(%d 段落块)" % len(story))
    return out


if __name__ == "__main__":
    for lg in ("zh", "en"):
        build(lg)
