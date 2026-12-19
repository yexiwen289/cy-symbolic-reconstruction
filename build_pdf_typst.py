#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""成熟排版引擎 typst 直接编译：Markdown -> Typst 源 -> PDF。

不经过 HTML。使用 typst 编译引擎（pip 包 typst，自带 Rust 引擎），
公式经 build_pdf.tex2text 转为 Unicode 数学符号，由 typst 原生数学排版。
输出 PAPER_zh_typst.pdf / PAPER_en_typst.pdf。
"""
import os, re
import typst
import build_pdf as B

BASE = os.path.dirname(os.path.abspath(__file__))

PREAMBLE = """#set page(width: 210mm, height: 297mm, margin: (x: 22mm, y: 20mm))
#set text(font: "Noto Serif CJK SC", size: 10.5pt, lang: "zh")
#set par(justify: true, leading: 1.6em, first-line-indent: 2em)
#show heading.where(level: 1): set text(size: 18pt, weight: "bold")
#show heading.where(level: 2): set text(size: 13.5pt, weight: "bold")
#show heading.where(level: 3): set text(size: 11.5pt, weight: "bold")
#show heading: set block(above: 1.1em, below: 0.5em)
#set math.equation(numbering: none)
"""


def typst_inline(text):
    """Markdown 行内 -> typst 文本（公式用 $...$ typst 数学）。"""
    parts, pos = [], 0
    for m in B.INLINE_MATH.finditer(text):
        parts.append(("t", text[pos:m.start()]))
        parts.append(("m", m.group(1)))
        pos = m.end()
    parts.append(("t", text[pos:]))
    out = []
    for kind, val in parts:
        if kind == "m":
            tex = tex_to_typst_math(B.tex2text(val))
            out.append("$" + tex + "$")
        else:
            v = val.replace("\\", "\\\\")
            v = re.sub(r"\*\*(.+?)\*\*", r"*\1*", v)   # typst 粗体
            v = re.sub(r"`([^`]+?)`", r"`\1`", v)
            v = v.replace("#", "\\#").replace("<", "\\<").replace(">", "\\>")
            v = v.replace("$", "\\$")  # 防止误触发数学
            out.append(v)
    return "".join(out)


def tex_to_typst_math(tex):
    """把 tex2text 产出的带 <super>/<sub> 标签文本，转为 typst 数学语法。

    typst 的上下标默认只作用于下一个原子；统一加括号可彻底消除歧义
    （如 Π_m≅⨁_wℤ 中的 _wℤ 会被误读为变量 wℤ）。
    """
    # 剥离 tex2text 为 reportlab 生成的行内字体标签（typst 用全局中文字体）
    tex = re.sub(r"<font name=\"[^\"]+\">(.*?)</font>", r"\1", tex)
    # typst 数学模式不识别中文变量，中文文本需用 text() 包裹
    tex = re.sub(r"[\u4e00-\u9fff]+", lambda m: 'text("' + m.group(0) + '")', tex)
    # 还原 tex2text 为 reportlab 做的 XML 转义
    tex = tex.replace("&gt;", ">").replace("&lt;", "<").replace("&amp;", "&")
    # typst 中 # 是代码标记，数学里的计数符需转义
    tex = tex.replace("#", "\\#")
    # 递归下降解析嵌套的 <sub>/<super> 标签（如 l_(i>0) 里含嵌套下标）
    def parse(s, pos=0):
        res = []
        while pos < len(s):
            if s.startswith("<sub>", pos) or s.startswith("<super>", pos):
                is_sup = s.startswith("<super>", pos)
                tag = "super" if is_sup else "sub"
                depth, pos = 1, pos + len("<" + tag + ">")
                inner_start = pos
                while pos < len(s) and depth > 0:
                    if s.startswith("<" + tag + ">", pos):
                        depth += 1; pos += len("<" + tag + ">")
                    elif s.startswith("</" + tag + ">", pos):
                        depth -= 1
                        if depth == 0: break
                        pos += len("</" + tag + ">")
                    else:
                        pos += 1
                inner = s[inner_start:pos]
                pos += len("</" + tag + ">")
                mark = "^" if is_sup else "_"
                res.append(mark + "(" + parse(inner, 0) + ")")
            else:
                res.append(s[pos]); pos += 1
        return "".join(res)

    tex = parse(tex, 0)
    # typst 把相邻字母读成单一变量（如 vn 是变量而非 v·n），隐乘积需空格分隔。
    # 注意：必须在 parse 之后做，否则会拆坏 <sub>/<super> 标签；
    # 同时保护 text("...") 内的内容与标准函数名。
    funcs = ["log", "ln", "exp", "ker", "gcd", "det", "dim", "min", "max", "Hom", "lim", "sup", "inf"]
    slots = []
    def hold(m):
        slots.append(m.group(0)); return "\x02F%d\x02" % (len(slots) - 1)
    # 先保护 text("...")
    tex = re.sub(r'text\("[^"]*"\)', hold, tex)
    # 再保护函数名
    tex = re.sub(r"\b(" + "|".join(funcs) + r")\b", hold, tex)
    # 任意两个 Unicode 字母之间插空格（gΓ -> g Γ, vn -> v n）
    import regex
    tex = regex.sub(r"(?<=\p{L})(?=\p{L})", " ", tex)
    # 二元运算符两侧补空格，否则 c·c 会被读成单一变量 c·
    tex = re.sub(r"\s*([·×÷±≤≥≠≅≈∈∉⊆∪∩])\s*", r" \1 ", tex)
    tex = re.sub(r"\x02F(\d+)\x02", lambda m: slots[int(m.group(1))], tex)
    # typst 数学模式里孤立 * 报 "unexpected star"；转义为字面星号（卷积运算符）。
    tex = tex.replace("*", "\\*")
    return tex


def convert(md_text, lang="zh"):
    sup = "图" if lang == "zh" else "Figure"
    lines = md_text.split("\n")
    out, i, n = [], 0, len(lines)
    while i < n:
        line = lines[i].strip()
        if not line:
            i += 1; continue

        # 块公式
        if line.startswith("$$"):
            if line == "$$":
                i += 1; buf = []
                while i < n and lines[i].strip() != "$$":
                    buf.append(lines[i]); i += 1
                i += 1
            else:
                buf = [line[2:].rstrip("$")]; i += 1
            tex = tex_to_typst_math(B.tex2text("\n".join(buf)))
            out.append("$ " + tex + " $")
            out.append("")
            continue

        # 图片 -> typst figure（矢量 SVG，路径相对 typ 文件所在目录）
        m = re.match(r"^!\[(.*?)\]\((.*?)\)$", line)
        if m:
            caption, path = m.group(1), m.group(2)
            out.append("#figure(image(\"%s\", width: 92%%),\n  supplement: [%s],\n  caption: [%s])"
                       % (path, sup, typst_inline(caption)))
            out.append("")
            i += 1; continue

        # 代码块 -> typst raw block
        if line.startswith("```"):
            i += 1; buf = []
            while i < n and not lines[i].strip().startswith("```"):
                buf.append(lines[i]); i += 1
            i += 1
            out.append("```\n" + "\n".join(buf) + "\n```")
            out.append("")
            continue

        # 表格 -> typst 表格
        if line.startswith("|"):
            tbl = []
            while i < n and lines[i].strip().startswith("|"):
                tbl.append(lines[i].strip()); i += 1
            rows, header = [], None
            for r, rowstr in enumerate(tbl):
                cells = [c.strip() for c in rowstr.strip("|").split("|")]
                if all(re.fullmatch(r":?-{2,}:?", c) for c in cells):
                    continue
                cells = [typst_inline(c) for c in cells]
                if header is None:
                    header = cells
                else:
                    rows.append(cells)
            if header:
                cols = len(header)
                widths = "(" + ", ".join(["1fr"] * cols) + ")"
                out.append("#table(columns: %s," % widths)
                out.append("  inset: 4pt, stroke: 0.5pt,")
                for c in header:
                    out.append("  [*%s*]," % c)
                for row in rows:
                    for c in row:
                        out.append("  [%s]," % c)
                out.append(")")
                out.append("")
            continue

        # 标题
        m = re.match(r"^(#{1,3})\s+(.*)$", line)
        if m:
            lvl = len(m.group(1))
            out.append("=" * lvl + " " + typst_inline(m.group(2)))
            i += 1; continue

        if re.fullmatch(r"-{3,}", line):
            out.append("#line(length: 100%, stroke: 0.5pt + gray)")
            i += 1; continue

        if line.startswith(">"):
            # 用内容块 [...] 而非代码参数 (...)；后者会把 * 等当 typst 代码运算符。
            out.append("#quote[" + typst_inline(line.lstrip("> ")) + "]")
            i += 1; continue

        m = re.match(r"^[-*]\s+(.*)$", line)
        if m:
            out.append("- " + typst_inline(m.group(1)))
            i += 1; continue
        m = re.match(r"^\d+\.\s+(.*)$", line)
        if m:
            out.append("+ " + typst_inline(m.group(1)))
            i += 1; continue

        # 段落：合并续行
        buf = [line]; i += 1
        while i < n:
            nxt = lines[i].strip()
            if (not nxt or nxt.startswith(("#", "$$", "```", "|", ">", "-", "!["))
                    or re.match(r"^\d+\.\s", nxt)):
                break
            buf.append(nxt); i += 1
        out.append(typst_inline(" ".join(buf)))
        out.append("")
    return PREAMBLE + "\n".join(out)


def build(lang):
    src = os.path.join(BASE, lang, "PAPER.md")
    typ = os.path.join(BASE, lang, "PAPER.typ")
    out = os.path.join(BASE, "PAPER_%s_typst.pdf" % lang)
    md = open(src, encoding="utf-8").read()
    t = convert(md)
    open(typ, "w", encoding="utf-8").write(t)
    typst.compile(typ, output=out)
    print("生成", out)
    return out


if __name__ == "__main__":
    for lg in ("zh", "en"):
        build(lg)
