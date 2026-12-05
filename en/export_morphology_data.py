#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Export the wrapping morphologies of the 92 instanton numbers to JSON for interactive HTML use."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import wrapping_morphology as W

HERE = os.path.dirname(os.path.abspath(__file__))
truth_path = os.path.join(HERE, "results2", "x18_new_instantons.json")
if not os.path.exists(truth_path):
    _other = "en" if os.path.basename(HERE) == "zh" else "zh"
    truth_path = os.path.join(HERE, "..", _other, "results2", "x18_new_instantons.json")
truth = json.load(open(truth_path))["new_instantons"]

morphs = []
for key, val in sorted(truth.items(), key=lambda kv: (int(kv[0].split(",")[0]) + int(kv[0].split(",")[1]),
                                                     int(kv[0].split(",")[0]))):
    j, k = map(int, key.split(","))
    morphs.append(W.decode(j, k, val, mmax=4))

out = {"count": len(morphs), "morphologies": morphs,
       "note": "每个 n_{j,k} 的缠绕形态：[C]=j[C1]+k[C2]；张量权重(j^3,j^2 k,j k^2,k^3)；m重覆盖塔"}
p = os.path.join(HERE, "results2", "MORPHOLOGY_DATA.json")
with open(p, "w") as f:
    json.dump(out, f, indent=2, ensure_ascii=False)
print("wrote", p, len(morphs))
