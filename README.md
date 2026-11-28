# Calabi–Yau 模空间度规的符号重构

本仓库包含单参数与双参数 Calabi–Yau 三维流形 Kähler 势、度规、瞬子数的符号重构代码与结果,以及 flux 紧化真空研究。

## 核心结论
方法为 **HAE(全纯反常方程)结构先验驱动的符号回归**:把瞬子块的精确系数比硬编码为复合基,将共线性的连续拟合问题降维为整数识别问题。已确认这是**反演机而非发现机**——输出等于输入;新物理需换"文献未算完"的流形(见 `DISCOVERY_JOURNEY.md` §7–8)。

## 代码
| 文件 | 作用 |
|---|---|
| `cy_periods.py` | 单参数 Quintic PF/Frobenius/镜像映射/Yukawa/度规 |
| `cy_periods2.py` | 双参数 X8(1,1,2,2,2) PF/二维 Möbius 反演/交叉多重对数 |
| `symbolic_geometry.py` / `symbolic_geometry2.py` | 特征库、余弦相似度 OMP、HAE 块先验、负面对照 |
| `metric_reconstruct.py` / `metric_reconstruct2.py` | 重构主程序、曲率、对称性、可视化 |
| `flux_final.py` / `flux_scan3.py` / `finalize_flux.py` | flux 势、KKLT 真空扫描、有效性判定 |

## 结果与报告
- `results/REPORT.md` — 单参数报告
- `results2/PAPER.md` — 双参数 JHEP 草稿
- `results2/FLUX_RESULTS.md` — flux 真空与交叉瞬子对照
- `PAPER_ZH.md` / `PAPER_EN.md` — 方法论与结果论文（中英文对照）
- `results2/X18_STRUCTURE_SEARCH.md` — 新瞬子数关系搜索的否定报告
- `results2/X18_NEW_INSTANTONS.md` — X₁₈ 新瞬子数结果
- `results2/verification/VERIFICATION_REPORT.md` — 八级验证报告

## 复现
环境：Python 3.11；依赖：numpy、matplotlib、mpmath、sympy、reportlab、fonttools、cu2qu。
关键命令见 `PAPER_EN.md` 附录 A。

## 状态
代码、报告与机器可读验证证据已就绪。
