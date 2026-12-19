# 隐藏同构 / 隐藏对偶指纹扫描 — 审计日志

执行协议 S1–S8；全程 Fraction / 整数，零 float 进入主判定。
有限扫描（d<=6, k<=12），**不得表述为全称定理**。

| 步骤 | 命令 | 输入哈希 | 输出文件 | 输出哈希 | 判定 | 说明 |
|---|---|---|---|---|---|---|
| S1-S2 | `python3.11 hidden_iso.py` | d35329d50be18a03 | S1_S2_period_coeffs.json | e55aa668c461fd26 | PASS | 单参数电荷 209 个 Fraction 系数+规范电荷 |
| S2 | `python3.11 hidden_iso.py` | d35329d50be18a03 | S2_identifiability.json | 857fa7cfc8759b89 | PASS | 可辨识性 True |
| S3-S5 | `python3.11 hidden_iso.py` | d35329d50be18a03 | S3_S4_S5_records.json | 273f1ce8b70ae461 | PASS | 记录 219 条，KMAX=12 |
| S6-S7 | `python3.11 hidden_iso.py` | d35329d50be18a03 | S6_pairwise.json | 8a073ae2276a0db0 | PASS | 谱一致 744 对（TRIVIAL 744，非平凡 0）；滤过层 3 组；核 3 组 |
| S6c | `python3.11 hidden_iso.py --collapse` | d35329d50be18a03 | collapse_families.json | e01750bbc9cea154 | PASS | 非二项式塌缩族 3 个 |
| NEG | `python3.11 hidden_iso.py --negative` | d35329d50be18a03 | negative_control.json | d9347f50ac1fbeba | PASS | 假阳性 0 |
| S8 | `python3.11 hidden_iso.py` | d35329d50be18a03 | candidate_pairs.json | d88a6741a685fbda | PASS | 候选 0（已剔除 TRIVIAL） |
| RED | `python3.11 hidden_iso.py --red` | d35329d50be18a03 | instanton_red.json | db85504cc97552db | RED | 非整数瞬子数族 7 |
| AST | `python3.11 hidden_iso.py --ast` | d35329d50be18a03 | ast_isomorph.json | f3dce4644cbaa999 | PASS | 中英 AST 同构 True |

## RED 项（如实上报，不自行解释）

合法双参数族中出现非整数瞬子数者见 `instanton_red.json`，由 PI 做物理解释。

## 复现

```bash
cd zh && python3.11 hidden_iso.py            # 主扫描 S1–S8
cd zh && python3.11 hidden_iso.py --red      # 瞬子数 RED 检查（JKMAX=12）
cd zh && python3.11 hidden_iso.py --negative # 负面对照
```
