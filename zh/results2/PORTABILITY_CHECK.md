# 形式幂级数流水线的条件性可移植性验证

总判定：**PASS**

## 条件性泛化定理

满足 A1–A4 的 GKZ 系统可移植；这不是“任意 GKZ 系统无条件可移植”的证明。

1. A1：基础周期在 `Q[[w]]` 中，常数项非零。
2. A2：镜像映射为 `q_i = w_i U_i(w), U_i(0)=1`。
3. A3：Yukawa 由原点非零分母的代数式给出。
4. A4：Yukawa 展开为 Lambert 块的整数线性组合。

由 A2，`w_i=q_i U_i(w)^{-1}` 在 `Q[[q]]` 中有唯一固定点解；由 A1/A3，所有代入、求逆、链式法则封闭；由 A4，Möbius 反演恢复整数瞬子数。

## 检查项

| 检查 | 结果 |
|---|---|
| generic_formal_inverse | PASS |
| quintic | PASS |
| x8 | PASS |
| x18 | PASS |
| A4_residue_x18 | PASS |
| A4_residue_quintic | PASS |

详细证据见 `PORTABILITY_CHECK.json`。
