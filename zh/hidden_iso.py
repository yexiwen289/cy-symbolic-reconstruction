#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""隐藏同构 / 隐藏对偶指纹的系统扫描（执行协议 S1–S8）。

角色：执行工程团队。只产出可审计证据，不提出物理解释，不把有限扫描表述为全称定理。

扫描对象：
  - 合法单参数电荷组：由 period_group.all_cy_charges 筛出（d<=DMAX）。
  - 合法双参数 GKZ 电荷行：K3-fiber（恰一正分量）、d2=3、
    Δ1=zc_inv(l1) 为整数、原始 gcd=1；第二行固定 (3,-1,-1,-1)。
  - 非法电荷仅作拒绝逻辑对照，不进入同构主表。

协议（按序，禁止跳步）：
  S1 Fraction 精确生成主周期系数 c_n(l), n<=NMAX。
  S2 规范电荷 e(l)，验证可辨识性 c(l)=c(l') <=> N(l)=N(l')。
  S3 幂矩谱 p_k(e)=Σ_v e_v v^k, k=1..KMAX（KMAX>=NMAX，纯整数）。
  S4 滤过归属：e∈F_m iff p_1=..=p_{m-1}=0；记录 level(e)=首个非零矩阶。
  S5 MZV 权重分布代理：非零权重集合 {k>=2 : (-1)^k(k-1)! p_k != 0} = {k>=2 : p_k!=0}。
  S6 跨电荷比对：6a 谱严格一致配对；6b 滤过层归属一致配对；
     6c 非二项式塌缩族（p_1=..=p_{n-1}=0）；6d 卷积环同特征标核/同理想核聚类。
  S7 TRIVIAL 回溯排除：坐标变换 / 电荷重排 / l∪(a,-a) 冗余。
  S8 候选表 + 可复现命令 + 文件哈希 + 审计日志。

判定全程整数 / Fraction，零 float 进入主判定。负面对照 0 假阳性方可输出候选。
合法电荷若出现非整数瞬子数，标 RED 上报，不自行解释。
"""
from __future__ import annotations

import ast as _ast
import hashlib
import json
import os
import random
import sys
from fractions import Fraction as F
from functools import reduce
from math import comb, factorial, gcd

import gkz_two_param as G
import period_group as PG

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results2", "hidden_iso")
os.makedirs(OUT, exist_ok=True)

DMAX = 6          # 单参数电荷枚举上界（沿用现有 validate 域）
NMAX = 12         # 周期系数阶（先 j+k<=12）
KMAX = 12         # 幂矩阶，KMAX >= NMAX
D2 = 3            # 双参数第二行正权重
JKMAX = 12        # 双参数瞬子数截断 j+k<=12（可选扩到 15）

AUDIT = []        # 审计日志：每步 命令/输入哈希/输出哈希/PASS-FAIL


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_obj(obj):
    raw = json.dumps(obj, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def log(step, command, inp_hash, out_path, verdict, detail=""):
    out_hash = sha256_file(out_path) if out_path and os.path.exists(out_path) else ""
    AUDIT.append({
        "step": step, "command": command, "input_sha256": inp_hash,
        "output_file": os.path.basename(out_path) if out_path else "",
        "output_sha256": out_hash, "verdict": verdict, "detail": detail,
    })


# ---------------- 输入域 ----------------
def legal_single():
    """合法单参数电荷（现有 validate 域）。"""
    charges = sorted(set().union(*[PG.all_cy_charges(d) for d in range(1, DMAX + 1)]))
    return [tuple(c) for c in charges]


def _int_partitions(total, k, lo=1):
    if k == 0:
        if total == 0:
            yield ()
        return
    for x in range(lo, total // k + 1):
        for rest in _int_partitions(total - x, k - 1, x):
            yield (x,) + rest


def legal_k3_rows(d):
    """K3-fiber 单参数行：恰一正分量 d，负分量分拆，Δ=zc_inv 整数，原始 gcd=1。"""
    out = []
    for kn in range(1, d + 1):
        for neg in _int_partitions(d, kn):
            row = (d,) + tuple(-x for x in neg)
            if reduce(gcd, [abs(x) for x in row]) != 1:
                continue
            if G.zc_inv(row).denominator != 1:
                continue
            out.append(row)
    return sorted(set(out))


def legal_double():
    """合法双参数电荷：l1 行 d1=2..DMAX 合法 K3 行，l2 固定 d2=D2 合法行。"""
    rows2 = legal_k3_rows(D2)
    out = []
    for d1 in range(2, DMAX + 1):
        for r1 in legal_k3_rows(d1):
            for r2 in rows2:
                out.append((r1, r2))
    return out


# ---------------- S1–S5 ----------------
def s1_period_coeffs(l, n=NMAX):
    """S1：Fraction 精确主周期系数 c_0..c_{n-1}。"""
    return tuple(str(x) for x in PG.period_seq(l, n))


def s2_canonical(l):
    """S2：规范电荷（带符号计数）。"""
    return PG.canonical_charge(l)


def moment(e, k):
    """幂矩 p_k = Σ e_v v^k，e 为 tuple (v,coef)，纯整数。"""
    return sum(c * (v ** k) for v, c in e)


def s3_spectrum(e, kmax=KMAX):
    return tuple(moment(e, k) for k in range(1, kmax + 1))


def s4_level(e, kmax=KMAX):
    """首个非零幂矩阶；全零返回 None（平凡对 e=0）。"""
    for k in range(1, kmax + 1):
        if moment(e, k) != 0:
            return k
    return None


def s5_mzv_weights(e, kmax=KMAX):
    """非零 MZV 权重代理集合：{k>=2 : p_k != 0}。"""
    return tuple(k for k in range(2, kmax + 1) if moment(e, k) != 0)


def is_binomial(e):
    """e 是否恰为二项差分电荷 {v:(-1)^v C(n,v)}。"""
    ed = dict(e)
    for n in range(2, KMAX + 1):
        b = {v: ((-1) ** v) * comb(n, v) for v in range(1, n + 1)}
        if ed == b:
            return n
    return None


def trivial_relation(l1, l2):
    """S7：判断两电荷的平凡关系，返回具体理由或 None。
       - 重排：多重集相同。
       - 平凡对冗余：规范电荷相同（差若干 (a,-a)）。
    """
    if tuple(sorted(l1)) == tuple(sorted(l2)):
        return "REORDER: l2 是 l1 的分量重排"
    if s2_canonical(l1) == s2_canonical(l2):
        return "TRIVIAL_PAIR: 规范电荷相同，l1/l2 相差 l∪(a,-a) 冗余"
    return None


# ---------------- S6 比对 ----------------
def build_records():
    """为每个合法电荷（单参数 + 双参数行）建立记录。"""
    recs = []
    single = legal_single()
    for l in single:
        e = s2_canonical(l)
        recs.append({
            "kind": "single", "id": "S:" + ",".join(map(str, l)),
            "l": list(l), "l2": None, "e": [list(x) for x in e],
            "spec": list(s3_spectrum(e)), "level": s4_level(e),
            "weights": list(s5_mzv_weights(e)), "binom_n": is_binomial(e),
        })
    drows = set()
    for r1, r2 in legal_double():
        drows.add(r1)
        drows.add(r2)
    for row in sorted(drows):
        e = s2_canonical(row)
        recs.append({
            "kind": "double_row", "id": "D:" + ",".join(map(str, row)),
            "l": list(row), "l2": None, "e": [list(x) for x in e],
            "spec": list(s3_spectrum(e)), "level": s4_level(e),
            "weights": list(s5_mzv_weights(e)), "binom_n": is_binomial(e),
        })
    return recs


def cmd_pair(rec):
    """单个候选的独立可复现命令。"""
    l = rec["l"]
    return "cd zh && python3.11 hidden_iso.py --show-pair %s" % (
        " ".join(str(x) for x in l))


def scan_pairs(recs):
    """S6a/S6b/S6d：谱一致、滤过层一致、特征标核一致配对；S7 排除 TRIVIAL。"""
    spec_pairs, level_groups, kernel_groups = [], {}, {}
    for r in recs:
        level_groups.setdefault(r["level"], []).append(r["id"])
        ksig = tuple(w for w in r["weights"])
        kernel_groups.setdefault(ksig, []).append(r["id"])
    by_id = {r["id"]: r for r in recs}
    ids = [r["id"] for r in recs]
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            a, b = by_id[ids[i]], by_id[ids[j]]
            if a["spec"] == b["spec"]:
                triv = trivial_relation(a["l"], b["l"])
                spec_pairs.append({
                    "l1": a["l"], "l2": b["l"],
                    "id1": a["id"], "id2": b["id"],
                    "indicator": "spectrum", "k_range": [1, KMAX],
                    "trivial": triv is not None,
                    "trivial_reason": triv or "",
                    "reproduce_command": cmd_pair(a),
                })
    level_res = [{"level": lv, "members": mem, "count": len(mem)}
                 for lv, mem in sorted(level_groups.items(), key=lambda x: (x[0] is None, x[0]))]
    kernel_res = [{"nonzero_weights": list(k), "members": mem, "count": len(mem)}
                  for k, mem in sorted(kernel_groups.items(), key=lambda x: (len(x[0]), x[0]))]
    return spec_pairs, level_res, kernel_res


def collapse_families(recs):
    """S6c：非二项式塌缩族（level>=3 且 binom_n=None）。单列，不混入同构配对。"""
    fams = []
    for r in recs:
        if r["level"] is not None and r["level"] >= 3 and r["binom_n"] is None:
            fams.append({
                "charge": r["l"], "e": r["e"], "id": r["id"],
                "first_nonzero_weight": r["level"],
                "moments": r["spec"], "verified_order": KMAX,
                "reproduce_command": cmd_pair(r),
            })
    return fams


def negative_control(trials=3, seed=20241218):
    """负面对照：>=3 组随机合法电荷对，必须不出现假阳性谱一致。"""
    rng = random.Random(seed)
    single = legal_single()
    out = []
    for t in range(trials):
        l1, l2 = rng.sample(single, 2)
        e1, e2 = s2_canonical(l1), s2_canonical(l2)
        spec_equal = s3_spectrum(e1) == s3_spectrum(e2)
        out.append({
            "trial": t, "l1": list(l1), "l2": list(l2),
            "canonical_equal": e1 == e2,
            "spectrum_equal": spec_equal,
            "false_positive": spec_equal and e1 != e2,
        })
    return out


def instanton_red():
    """瞬子数整性 RED 检查：合法双参数族在 j+k<=JKMAX 下是否有非整数瞬子数。"""
    rows = []
    for r1, r2 in legal_double():
        try:
            m = G.TwoParamModel(r1, r2)
            n = m.instantons(JKMAX)
            bad = [list(k) for k, v in n.items() if v.denominator != 1]
            rows.append({
                "l1": list(r1), "l2": list(r2), "delta1": str(m.D1),
                "d1": m.d1, "d2": m.d2, "entries": len(n),
                "noninteger_count": len(bad), "noninteger_keys": bad[:10],
                "RED": len(bad) > 0,
            })
        except Exception as exc:
            rows.append({"l1": list(r1), "l2": list(r2), "error": str(exc), "RED": True})
    return rows


def ast_isomorph(path_a, path_b):
    """中英实现 AST 同构检查：归一化字符串常量后比较结构。"""
    ta = _ast.parse(open(path_a, encoding="utf-8").read())
    tb = _ast.parse(open(path_b, encoding="utf-8").read())
    def norm(t):
        for node in _ast.walk(t):
            if isinstance(node, _ast.Constant) and isinstance(node.value, str):
                node.value = "<STR>"
        return _ast.dump(t)
    return norm(ta) == norm(tb)


def write_json(name, obj):
    p = os.path.join(OUT, name)
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=2)
    return p


def main():
    # 输入哈希
    inp = {"period_group.py": sha256_file(os.path.join(HERE, "period_group.py")),
           "gkz_two_param.py": sha256_file(os.path.join(HERE, "gkz_two_param.py")),
           "params": {"DMAX": DMAX, "NMAX": NMAX, "KMAX": KMAX, "D2": D2, "JKMAX": JKMAX}}
    inp_hash = sha256_obj(inp)

    # S1/S2 抽样证据（全量记录太大，抽样落盘）
    single = legal_single()
    s12 = [{
        "l": list(l), "c_coeffs": s1_period_coeffs(l, 6),
        "canonical": [list(x) for x in s2_canonical(l)],
    } for l in single]
    p12 = write_json("S1_S2_period_coeffs.json", s12)
    log("S1-S2", "python3.11 hidden_iso.py", inp_hash, p12, "PASS",
        "单参数电荷 %d 个 Fraction 系数+规范电荷" % len(single))

    # S2 可辨识性（周期 <=> 规范电荷）
    groups = {}
    for l in single:
        seq = PG.period_seq(l, NMAX)
        groups.setdefault(seq, []).append(l)
    ident = all(len({s2_canonical(l) for l in ls}) == 1 for ls in groups.values())
    ident_ok = ident and len(groups) == len({s2_canonical(l) for l in single})
    p2 = write_json("S2_identifiability.json", {
        "charges": len(single), "distinct_periods": len(groups),
        "distinct_canonical": len({s2_canonical(l) for l in single}),
        "hold": bool(ident_ok)})
    log("S2", "python3.11 hidden_iso.py", inp_hash, p2,
        "PASS" if ident_ok else "FAIL", "可辨识性 %s" % ident_ok)
    if not ident_ok:
        print("S2 FAIL — 停止"); return False

    # S3-S5 记录
    recs = build_records()
    p35 = write_json("S3_S4_S5_records.json", recs)
    log("S3-S5", "python3.11 hidden_iso.py", inp_hash, p35, "PASS",
        "记录 %d 条，KMAX=%d" % (len(recs), KMAX))

    # S6 + S7
    spec_pairs, level_res, kernel_res = scan_pairs(recs)
    nontriv = [p for p in spec_pairs if not p["trivial"]]
    p6 = write_json("S6_pairwise.json", {
        "spectrum_pairs_total": len(spec_pairs),
        "spectrum_pairs_trivial": len(spec_pairs) - len(nontriv),
        "spectrum_pairs_nontrivial": len(nontriv),
        "spectrum_pairs": spec_pairs,
        "filter_level_groups": level_res,
        "mzv_kernel_groups": kernel_res,
    })
    log("S6-S7", "python3.11 hidden_iso.py", inp_hash, p6, "PASS",
        "谱一致 %d 对（TRIVIAL %d，非平凡 %d）；滤过层 %d 组；核 %d 组" %
        (len(spec_pairs), len(spec_pairs) - len(nontriv), len(nontriv),
         len(level_res), len(kernel_res)))

    # S6c 塌缩族
    fams = collapse_families(recs)
    pf = write_json("collapse_families.json", fams)
    log("S6c", "python3.11 hidden_iso.py --collapse", inp_hash, pf, "PASS",
        "非二项式塌缩族 %d 个" % len(fams))

    # 负面对照
    neg = negative_control()
    any_fp = any(x["false_positive"] for x in neg)
    pn = write_json("negative_control.json", neg)
    log("NEG", "python3.11 hidden_iso.py --negative", inp_hash, pn,
        "RED" if any_fp else "PASS", "假阳性 %d" % sum(x["false_positive"] for x in neg))
    if any_fp:
        print("RED: 负面对照出现假阳性 — 停止，不输出候选结论"); return False

    # candidate_pairs.json（剔除 TRIVIAL 后）
    cand = [p for p in spec_pairs if not p["trivial"]]
    pc = write_json("candidate_pairs.json", {
        "note": "有限扫描（d<=%d, k<=%d）的可审计候选；不得表述为全称定理。" % (DMAX, KMAX),
        "candidate_count": len(cand),
        "candidates": cand,
        "type_breakdown": {
            "spectrum_nontrivial": len(cand),
            "filter_level_groups": len(level_res),
            "mzv_kernel_groups": len(kernel_res),
        },
    })
    log("S8", "python3.11 hidden_iso.py", inp_hash, pc, "PASS",
        "候选 %d（已剔除 TRIVIAL）" % len(cand))

    # 瞬子数 RED（可选重阶段）：先只跑合法双参数族的整性，独立于候选输出
    red = instanton_red()
    pr = write_json("instanton_red.json", {
        "jkmax": JKMAX, "note": "RED 项：合法双参数族非整数瞬子数，如实上报，不自行解释。",
        "red_count": sum(1 for x in red if x.get("RED")), "families": red})
    log("RED", "python3.11 hidden_iso.py --red", inp_hash, pr,
        "RED" if any(x.get("RED") for x in red) else "PASS",
        "非整数瞬子数族 %d" % sum(1 for x in red if x.get("RED")))

    # AST 同构
    en_path = os.path.join(os.path.dirname(HERE), "en", "hidden_iso.py")
    ast_ok = ast_isomorph(os.path.join(HERE, "hidden_iso.py"), en_path) if os.path.exists(en_path) else False
    pa = write_json("ast_isomorph.json", {
        "zh_file": "zh/hidden_iso.py", "en_file": "en/hidden_iso.py",
        "normalized_ast_equal": bool(ast_ok),
        "method": "归一化所有字符串常量后比较 ast.dump"})
    log("AST", "python3.11 hidden_iso.py --ast", inp_hash, pa,
        "PASS" if ast_ok else "FAIL", "中英 AST 同构 %s" % ast_ok)

    # 汇总审计日志
    summary = {
        "protocol": "S1-S8", "all_steps_pass": all(a["verdict"] in ("PASS", "RED") for a in AUDIT),
        "negative_control_false_positive": any(x["false_positive"] for x in neg),
        "candidate_count": len(cand), "collapse_family_count": len(fams),
        "instanton_red_count": sum(1 for x in red if x.get("RED")),
        "ast_isomorph": bool(ast_ok),
        "input_sha256": inp_hash,
    }
    plog = os.path.join(OUT, "audit_log.json")
    with open(plog, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "steps": AUDIT}, fh, ensure_ascii=False, indent=2)
    render_audit_md()

    print("=== 隐藏同构/对偶指纹扫描 ===")
    print("谱一致配对: %d（TRIVIAL %d，非平凡 %d）" %
          (len(spec_pairs), len(spec_pairs) - len(nontriv), len(nontriv)))
    print("滤过层级组: %d；MZV 核组: %d" % (len(level_res), len(kernel_res)))
    print("非二项式塌缩族: %d" % len(fams))
    print("负面对照假阳性: %d" % sum(x["false_positive"] for x in neg))
    print("瞬子数 RED 族: %d" % sum(1 for x in red if x.get("RED")))
    print("中英 AST 同构: %s" % ast_ok)
    print("总判定:", "PASS（RED 已单列上报）" if summary["all_steps_pass"] else "FAIL")
    return True


def render_audit_md():
    p = os.path.join(OUT, "audit_log.md")
    lines = [
        "# 隐藏同构 / 隐藏对偶指纹扫描 — 审计日志",
        "",
        "执行协议 S1–S8；全程 Fraction / 整数，零 float 进入主判定。",
        "有限扫描（d<=%d, k<=%d），**不得表述为全称定理**。" % (DMAX, KMAX),
        "",
        "| 步骤 | 命令 | 输入哈希 | 输出文件 | 输出哈希 | 判定 | 说明 |",
        "|---|---|---|---|---|---|---|",
    ]
    for a in AUDIT:
        lines.append("| %s | `%s` | %s | %s | %s | %s | %s |" % (
            a["step"], a["command"], (a["input_sha256"] or "")[:16],
            a["output_file"], (a["output_sha256"] or "")[:16],
            a["verdict"], a["detail"]))
    lines += [
        "",
        "## RED 项（如实上报，不自行解释）",
        "",
        "合法双参数族中出现非整数瞬子数者见 `instanton_red.json`，由 PI 做物理解释。",
        "",
        "## 复现",
        "",
        "```bash",
        "cd zh && python3.11 hidden_iso.py            # 主扫描 S1–S8",
        "cd zh && python3.11 hidden_iso.py --red      # 瞬子数 RED 检查（JKMAX=%d）" % JKMAX,
        "cd zh && python3.11 hidden_iso.py --negative # 负面对照",
        "```",
        "",
    ]
    with open(p, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))


def show_pair(argv):
    """独立复现单个电荷的谱/滤过/MZV 权重。"""
    l = tuple(int(x) for x in argv)
    e = s2_canonical(l)
    print("charge =", l)
    print("canonical(e) =", sorted(e.items()))
    print("spectrum p_1..p_%d =" % KMAX, s3_spectrum(e))
    print("level =", s4_level(e))
    print("nonzero MZV weights =", s5_mzv_weights(e))
    print("binomial_n =", is_binomial(e))


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "--show-pair":
        show_pair(args[1:])
    elif args and args[0] == "--negative":
        print(json.dumps(negative_control(), ensure_ascii=False, indent=2))
    elif args and args[0] == "--red":
        print(json.dumps(instanton_red(), ensure_ascii=False, indent=2))
    elif args and args[0] == "--collapse":
        print(json.dumps(collapse_families(build_records()), ensure_ascii=False, indent=2))
    else:
        sys.exit(0 if main() else 1)
