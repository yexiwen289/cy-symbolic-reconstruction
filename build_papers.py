#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""用成熟排版引擎 typst 直接编译两篇新论文（THEORY / ALGORITHM）的中英 PDF。

不经过 HTML。复用 build_pdf_typst.convert 的 Markdown -> Typst 转换。
输出 THEORY_zh.pdf / THEORY_en.pdf / ALGORITHM_zh.pdf / ALGORITHM_en.pdf。
"""
import os
import typst
from build_pdf_typst import convert

BASE = os.path.dirname(os.path.abspath(__file__))

PAPERS = [
    ("zh", "THEORY", "THEORY_zh.pdf"),
    ("en", "THEORY", "THEORY_en.pdf"),
    ("zh", "ALGORITHM", "ALGORITHM_zh.pdf"),
    ("en", "ALGORITHM", "ALGORITHM_en.pdf"),
]


def build(lang, stem, outname):
    src = os.path.join(BASE, lang, stem + ".md")
    typ = os.path.join(BASE, lang, stem + ".typ")
    out = os.path.join(BASE, outname)
    md = open(src, encoding="utf-8").read()
    open(typ, "w", encoding="utf-8").write(convert(md, lang=lang))
    typst.compile(typ, output=out)
    print("生成", out)
    return out


if __name__ == "__main__":
    for lang, stem, outname in PAPERS:
        build(lang, stem, outname)
