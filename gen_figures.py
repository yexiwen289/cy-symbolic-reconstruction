#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""为算法论文生成矢量对比图（SVG，文字转路径，typst 直接嵌入）。

数据全部取自 zh/_exploration/SUPPORT_DISCOVERY_REPORT.md 的公平基准实测表，
同语言纯 Python、双方无先验支撑、输入完全相同。不作任何插值或编造。
生成 4 张图：zh/en 各两张（benchmark 耗时对比、speedup 加速比曲线）。
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import numpy as np
import os

BASE = os.path.dirname(os.path.abspath(__file__))

# matplotlib 不自动索引 .ttc 字体集合，显式加载（含全部简体汉字）
for _fp in ("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
            "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"):
    if os.path.exists(_fp):
        fm.fontManager.addfont(_fp)
ZH_FONT = "Noto Sans CJK JP"   # addfont 后 ttc 的显示名；含全部 CJK 字形

# ---- 真实实测数据（SUPPORT_DISCOVERY_REPORT.md + 新算法 recover_charge.py 端到端基准） ----
# 同语言纯 Python、双方无先验支撑、输入完全相同；d=2003/4001 为 O(1) 渐近解新文件实测。
D = np.array([101, 503, 997, 2003, 4001])
T_TRAD = np.array([0.0046, 0.443, 3.50, 29.60, 277.11])       # 传统因式分解，秒
T_OURS = np.array([0.00004, 0.00010, 0.00015, 0.000200, 0.000222])  # O(1) 二矩直解，秒
SPEEDUP = np.array([115, 4302, 22606, 147688, 1250057])       # 实测加速倍数

# 语言相关文本
TXT = {
    "zh": {
        "trad": "传统因式分解 (O(d³))",
        "ours": "O(1) 渐近解 · 本算法 (O(1))",
        "xlabel": "电荷行维数 d",
        "ylabel": "耗时 (秒, 对数轴)",
        "title": "同语言纯 Python · 同输入 · 无先验支撑",
        "speed_ylabel": "实测加速倍数 (对数轴)",
        "speed_title": "加速比随 d 增长，远超 20× / 100× 目标",
        "goal_normal": "普通目标 20×",
        "goal_ideal": "理想目标 100×",
        "font": ZH_FONT,
    },
    "en": {
        "trad": "Traditional factorization (O(d³))",
        "ours": "O(1) asymptotic solve, ours (O(1))",
        "xlabel": "Charge row dimension d",
        "ylabel": "Runtime (seconds, log scale)",
        "title": "Same-language pure Python · identical input · no prior support",
        "speed_ylabel": "Measured speedup (log scale)",
        "speed_title": "Speedup grows with d, far beyond the 20× / 100× targets",
        "goal_normal": "Normal target 20×",
        "goal_ideal": "Ideal target 100×",
        "font": "DejaVu Sans",
    },
}


def style():
    plt.rcParams["svg.fonttype"] = "path"   # 文字转矢量路径，typst 无需字体即可渲染
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["font.size"] = 10
    plt.rcParams["axes.edgecolor"] = "#333333"
    plt.rcParams["axes.linewidth"] = 0.8
    plt.rcParams["grid.color"] = "#cccccc"
    plt.rcParams["grid.linewidth"] = 0.5
    plt.rcParams["grid.alpha"] = 0.6


def fig_benchmark(lang):
    t = TXT[lang]
    plt.rcParams["font.family"] = t["font"]
    fig, ax = plt.subplots(figsize=(7.0, 4.3), dpi=160)
    x = np.arange(len(D))
    w = 0.36
    c_trad = "#9c3d2e"   # 传统：暗红
    c_ours = "#1f6fa8"   # 本算法：蓝
    b1 = ax.bar(x - w / 2, T_TRAD, w, color=c_trad, edgecolor="white",
                label=t["trad"], zorder=3)
    b2 = ax.bar(x + w / 2, T_OURS, w, color=c_ours, edgecolor="white",
                label=t["ours"], zorder=3)
    # 柱顶标加速倍数
    for i, (a, b) in enumerate(zip(T_TRAD, T_OURS)):
        ax.text(x[i] - w / 2, a * 1.15, f"{a:g}", ha="center", va="bottom",
                fontsize=8, color=c_trad)
        ax.text(x[i] + w / 2, b * 1.15, f"{b:g}", ha="center", va="bottom",
                fontsize=8, color=c_ours)
        ax.text(x[i], a * 4.5, f"{SPEEDUP[i]:,}×", ha="center", va="bottom",
                fontsize=9, fontweight="bold", color="#222222")
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 3e3)
    ax.set_xticks(x)
    ax.set_xticklabels([str(d) for d in D])
    ax.set_xlabel(t["xlabel"])
    ax.set_ylabel(t["ylabel"])
    ax.set_title(t["title"], fontsize=9.5, color="#555555", pad=8)
    ax.grid(axis="y", zorder=0)
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    fig.tight_layout()
    p = os.path.join(BASE, lang, "fig_benchmark.svg")
    fig.savefig(p, format="svg", bbox_inches="tight")
    plt.close(fig)
    print("生成", p)


def fig_speedup(lang):
    t = TXT[lang]
    plt.rcParams["font.family"] = t["font"]
    fig, ax = plt.subplots(figsize=(7.0, 4.3), dpi=160)
    ax.plot(D, SPEEDUP, "o-", color="#1f6fa8", linewidth=2, markersize=8,
            markerfacecolor="#1f6fa8", markeredgecolor="white", markeredgewidth=1,
            zorder=4)
    for d, s in zip(D, SPEEDUP):
        ax.annotate(f"{s:,}×", (d, s), textcoords="offset points",
                    xytext=(0, 10), ha="center", fontsize=9, fontweight="bold")
    ax.axhline(20, color="#7a8b3a", linestyle="--", linewidth=1.2, zorder=2)
    ax.axhline(100, color="#b8862b", linestyle="--", linewidth=1.2, zorder=2)
    ax.text(D[-1] * 1.02, 20, "  " + t["goal_normal"], va="center",
            fontsize=9, color="#7a8b3a")
    ax.text(D[-1] * 1.02, 100, "  " + t["goal_ideal"], va="center",
            fontsize=9, color="#b8862b")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(D)
    ax.set_xticklabels([str(d) for d in D])
    ax.set_xlim(80, 8000)
    ax.set_ylim(8, 8e6)
    ax.set_xlabel(t["xlabel"])
    ax.set_ylabel(t["speed_ylabel"])
    ax.set_title(t["speed_title"], fontsize=9.5, color="#555555", pad=8)
    ax.grid(True, which="both", zorder=0)
    fig.tight_layout()
    p = os.path.join(BASE, lang, "fig_speedup.svg")
    fig.savefig(p, format="svg", bbox_inches="tight")
    plt.close(fig)
    print("生成", p)


if __name__ == "__main__":
    style()
    for lang in ("zh", "en"):
        fig_benchmark(lang)
        fig_speedup(lang)
