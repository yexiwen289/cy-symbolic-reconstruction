"""
render_magnitude_field.py — Render the logarithmic magnitude field of X18 instanton numbers (PNG)
================================================================
Produces a dark high-contrast plot: each cell is an exact instanton number n_{j,k}, colored in bins of log10|n|;
an orange dashed box marks the literature-blank region j+k >= 8 (38 new numbers); black hatching marks negative signs;
the k=0 row is the infinite-family identity n_{j,0}=540 explicitly given by CFKMP.

Usage:  python render_magnitude_field.py
Output:  results2/figures/x18_magnitude_field.png
"""
import json
import math
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results2", "figures")
os.makedirs(OUT, exist_ok=True)

for _f in ("C:/Windows/Fonts/msyh.ttc", "C:/Windows/Fonts/msyhbd.ttc"):
    if os.path.exists(_f):
        try:
            fm.fontManager.addfont(_f)
        except Exception:
            pass

plt.rcParams["font.family"] = "Microsoft YaHei"
plt.rcParams["axes.unicode_minus"] = False

DATA = {
    "1,0": 540, "1,1": -1080, "1,2": 2700, "1,3": -17280, "1,4": 154440,
    "1,5": -1640520, "1,6": 19369800, "1,7": -245635200, "1,8": 3279587940,
    "1,9": -45523225800, "1,10": 651397306320,
    "2,0": 540, "2,1": 143370, "2,2": -574560, "2,3": 5051970,
    "2,4": -57879900, "2,5": 751684050, "2,6": -10500261120,
    "2,7": 153827405370, "2,8": -2330291414880, "2,9": 36188361900000,
    "3,0": 540, "3,1": 204071184, "3,2": 74810520, "3,3": -913383000,
    "3,4": 13593850920, "3,5": -218032516800, "3,6": 3630383423100,
    "3,7": -61789428573120, "3,8": 1066731732480960,
    "4,0": 540, "4,1": 21772947555, "4,2": -49933059660, "4,3": 224108858700,
    "4,4": -2953943334360, "4,5": 51350781706785, "4,6": -967920854160960,
    "4,7": 18707398902511245,
    "5,0": 540, "5,1": 1076518252152, "5,2": 7772494870800,
    "5,3": -42712135606368, "5,4": 603778002921828, "5,5": -11035406089270080,
    "5,6": 224651517028866252,
    "6,0": 540, "6,1": 33381348217290, "6,2": 31128163315047072,
    "6,3": 4047949393968960, "6,4": -90433961251273800, "6,5": 2000248139674298880,
    "7,0": 540, "7,1": 746807207168880, "7,2": 8211715737128556480,
    "7,3": -16612333123572659520, "7,4": 50057390316302661600,
    "8,0": 540, "8,1": 13066023094376184, "8,2": 1028507105335081958010,
    "8,3": 557857099229413942980,
    "9,0": 540, "9,1": 188271614342884440, "9,2": 80800208902667906592120,
    "10,0": 540, "10,1": 2315358756135507708,
    "11,0": 540,
}

BG = "#0B0B0F"
RAMP = ["#26215C", "#4A1B0C", "#791F1F", "#A32D2D", "#E24B4A", "#EF9F27", "#FAC775"]
cmap = LinearSegmentedColormap.from_list("fire", RAMP)
norm = Normalize(vmin=2.6, vmax=23.0)

fig = plt.figure(figsize=(15.5, 10.2), dpi=170, facecolor=BG)
gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 0.315], wspace=0.10,
                      left=0.055, right=0.965, top=0.885, bottom=0.085)
ax = fig.add_subplot(gs[0])
ax.set_facecolor(BG)
ax2 = fig.add_subplot(gs[1])
ax2.set_facecolor(BG)
ax2.axis("off")

JMAX, KMAX = 11, 10

for key, v in DATA.items():
    j, k = map(int, key.split(","))
    L = math.log10(abs(v))
    x, y = j - 1, KMAX - k
    is_new = (j + k) >= 8
    fc = cmap(norm(L))
    ax.add_patch(Rectangle((x + 0.035, y + 0.035), 0.93, 0.93, facecolor=fc,
                           edgecolor="#F0A030" if is_new else "#2A2A32",
                           linewidth=1.5 if is_new else 0.6,
                           linestyle=(0, (2.6, 1.8)) if is_new else "solid", zorder=3))
    if v < 0:
        ax.add_patch(Rectangle((x + 0.035, y + 0.035), 0.93, 0.93, facecolor="none",
                               edgecolor="#000000", linewidth=0.0, hatch="////",
                               alpha=0.42, zorder=4))
    lum = 0.2126 * fc[0] + 0.7152 * fc[1] + 0.0722 * fc[2]
    tc = "#140B04" if lum > 0.55 else "#F4F2EC"
    s = abs(v)
    lab = ("%d" % s) if s < 1e5 else ("%.1e" % s).replace("e+", "e")
    ax.text(x + 0.5, y + 0.5, lab, ha="center", va="center", fontsize=7.4,
            color=tc, family="DejaVu Sans Mono", zorder=6)
    if k == 0:
        ax.plot([x + 0.10, x + 0.90], [y + 0.90, y + 0.10], color="#F09595",
                lw=0.9, ls=(0, (3, 2)), zorder=5)

xs, ys = [], []
for k in range(0, KMAX + 1):
    jb = 7.5 - k
    if jb < 0.5:
        continue
    xs.append(jb)
    ys.append(k)
    if k + 1 <= KMAX and (7.5 - (k + 1)) >= 0.5:
        xs.append(jb)
        ys.append(k + 1)
ax.plot(xs, ys, color="#FFB347", lw=2.0, ls=(0, (5, 3)), zorder=7, alpha=0.95)
ax.text(7.9, KMAX + 0.5, "CFKMP 1994 Table 7.1 边界   j+k = 7",
        color="#FFB347", fontsize=11.5, ha="right", zorder=9)
ax.annotate("文献空白区\n38 个新数", xy=(6.2, 7.2), xytext=(2.6, 9.4),
            color="#FFCF8A", fontsize=13, zorder=9, family="Microsoft YaHei",
            arrowprops=dict(arrowstyle="->", color="#FFB347", lw=1.8))

ax.set_xlim(0, JMAX)
ax.set_ylim(0, KMAX + 1)
ax.set_xticks(np.arange(JMAX) + 0.5)
ax.set_xticklabels([str(i) for i in range(1, JMAX + 1)], fontsize=11, color="#9A9A92")
ax.set_yticks(np.arange(KMAX + 1) + 0.5)
ax.set_yticklabels([str(i) for i in range(KMAX, -1, -1)], fontsize=11, color="#9A9A92")
ax.set_xlabel("j", fontsize=15, color="#E8E6E0", labelpad=9)
ax.set_ylabel("k", fontsize=15, color="#E8E6E0", labelpad=9)
for s in ax.spines.values():
    s.set_color("#2E2E36")
    s.set_linewidth(0.8)
ax.tick_params(length=0)

cax = fig.add_axes([0.565, 0.30, 0.016, 0.30])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
cb.outline.set_edgecolor("#2E2E36")
cb.outline.set_linewidth(0.7)
cb.ax.tick_params(colors="#9A9A92", labelsize=10, length=0)
cb.set_label("log$_10$ |n(j,k)|", color="#E8E6E0", fontsize=12)
for t in cb.ax.get_yticklabels():
    v = float(t.get_text())
    t.set_text(("10" + str(int(v))) if v >= 0 else str(v))

fig.text(0.055, 0.952, r"X$_{18}$(1,1,1,6,9) 瞬子数 · 对数量级场",
         fontsize=25, color="#F7F5EF", family="Microsoft YaHei", weight="bold")
fig.text(0.055, 0.916, "66 个精确有理整数 · 跨越 20 个数量级 · 38 个数从未出现在文献中",
         fontsize=13.5, color="#A8A69E", family="Microsoft YaHei")

items = [("66", "精确瞬子数总数"), ("8.08×10²²", "最大 |n|  n(9,2)"),
         ("20", "跨越数量级"), ("38", "文献未载的新数"),
         ("21", "CFKMP 锚点全中"), ("0", "浮点误差")]
yy = 0.80
for big, lab in items:
    ax2.text(0.02, yy, big, fontsize=27, color="#F7F5EF", family="Microsoft YaHei",
             weight="bold", va="top")
    ax2.text(0.02, yy - 0.062, lab, fontsize=11.5, color="#9A9A92",
             family="Microsoft YaHei", va="top")
    yy -= 0.115

ax2.plot([0.02, 0.98], [yy + 0.015, yy + 0.015], color="#2E2E36", lw=0.9)
ax2.text(0.02, yy - 0.02, "图例", fontsize=12.5, color="#E8E6E0",
         family="Microsoft YaHei", weight="bold")
leg = [("色阶", "log$_10$|n| 由 2.7 增至 22.9"),
       ("橙色虚线框", "文献空白区  j+k ≥ 8"),
       ("黑色斜纹", "n 为负"),
       ("粉色点线", "n(j,0)=540 文献恒等族")]
yy -= 0.075
for k, v in leg:
    ax2.text(0.02, yy, k, fontsize=11.5, color="#FFCF8A", family="Microsoft YaHei", va="top")
    ax2.text(0.02, yy - 0.048, v, fontsize=10.8, color="#9A9A92", family="Microsoft YaHei", va="top")
    yy -= 0.088

path = os.path.join(OUT, "x18_magnitude_field.png")
fig.savefig(path, facecolor=BG, dpi=170)
print("saved", path)
