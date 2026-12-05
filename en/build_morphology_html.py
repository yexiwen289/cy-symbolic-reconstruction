#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate interactive HTML from the 92 wrapping-morphology records (data embedded; opens directly via file://)."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
data = json.load(open(os.path.join(HERE, "results2", "MORPHOLOGY_DATA.json")))
DATA_JSON = json.dumps(data["morphologies"], ensure_ascii=False, separators=(",", ":"))

TPL = r"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width,initial-scale=1"/>
<title>X18 瞬子数 · 缠绕形态图谱</title>
<style>
:root{--bg:#0b1020;--panel:#141b2e;--line:#26304a;--fg:#e6ecff;--mut:#8fa0c8;
      --pos:#ff5a5f;--neg:#2ecc71;--acc:#7aa2ff;--hi:#ffd166}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);
     font-family:-apple-system,"PingFang SC","Microsoft YaHei",sans-serif;line-height:1.6}
.wrap{max-width:1180px;margin:0 auto;padding:28px 20px 60px}
h1{font-size:26px;margin:0 0 6px}
.sub{color:var(--mut);font-size:14px;margin-bottom:22px}
.legend{display:flex;gap:18px;flex-wrap:wrap;font-size:13px;color:var(--mut);margin-bottom:18px}
.legend b{color:var(--fg)}
.dot{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:5px}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(74px,1fr));gap:6px;margin-bottom:26px}
.cell{aspect-ratio:1;border:1px solid var(--line);border-radius:8px;cursor:pointer;
      display:flex;flex-direction:column;align-items:center;justify-content:center;
      background:var(--panel);transition:.15s;padding:2px;position:relative}
.cell:hover{transform:translateY(-2px);border-color:var(--acc)}
.cell.sel{border-color:var(--hi);box-shadow:0 0 0 2px var(--hi)}
.cell .bd{font-size:11px;color:var(--mut)}
.cell .vl{font-size:12px;font-weight:700;margin-top:2px;word-break:break-all;text-align:center;line-height:1.15}
.cell .sign{position:absolute;top:3px;right:5px;font-size:9px}
.panel{background:var(--panel);border:1px solid var(--line);border-radius:14px;padding:22px}
.panel h2{font-size:18px;margin:0 0 4px}
.tag{display:inline-block;background:#1d2942;color:var(--acc);border-radius:6px;
     padding:2px 9px;font-size:12px;margin:2px 4px 2px 0}
.sec{margin-top:16px}
.sec h3{font-size:14px;color:var(--hi);margin:0 0 8px;border-bottom:1px solid var(--line);padding-bottom:5px}
.wrow{display:flex;gap:8px;flex-wrap:wrap}
.wbox{background:#101729;border:1px solid var(--line);border-radius:8px;padding:8px 12px;min-width:92px}
.wbox .k{font-size:11px;color:var(--mut)}
.wbox .v{font-size:16px;font-weight:700}
.tower{font-family:ui-monospace,Menlo,monospace;font-size:12.5px;color:var(--fg)}
.tower div{padding:3px 0;border-bottom:1px dashed var(--line)}
.tower .m{color:var(--acc)}
.big{font-size:22px;font-weight:800;margin:6px 0}
.formula{background:#0d1426;border-left:3px solid var(--acc);padding:10px 14px;
         border-radius:0 8px 8px 0;font-family:ui-monospace,monospace;font-size:13px;color:#bcd0ff}
.note{color:var(--mut);font-size:12.5px;margin-top:18px;border-top:1px solid var(--line);padding-top:12px}
.ctrl{display:flex;gap:10px;margin-bottom:14px;flex-wrap:wrap;align-items:center}
.ctrl button{background:#1d2942;color:var(--fg);border:1px solid var(--line);border-radius:7px;
             padding:6px 13px;cursor:pointer;font-size:13px}
.ctrl button:hover{border-color:var(--acc)}
.ctrl .count{color:var(--mut);font-size:13px}
</style>
</head>
<body>
<div class="wrap">
<h1>X18 瞬子数 · 缠绕形态图谱</h1>
<div class="sub">每个数字 n<sub>j,k</sub> = 曲线类 [C]=j[C₁]+k[C₂] 上的 BPS 态计数。点选格子查看它的完整缠绕形态。</div>
<div class="legend">
<span><b>三层结构</b></span>
<span><i class="dot" style="background:var(--acc)"></i>① 格点 (j,k)：缠绕体积 j·t₁+k·t₂</span>
<span><i class="dot" style="background:var(--hi)"></i>② 张量权重 (j³,j²k,jk²,k³)</span>
<span><i class="dot" style="background:var(--pos)"></i>③ m 重覆盖塔 Q/(1−Q)=ΣQᵐ</span>
</div>
<div class="ctrl">
<button onclick="filter('all')">全部</button>
<button onclick="filter('new')">文献空白区 (j+k≥8)</button>
<button onclick="filter('k0')">k=0 恒等族</button>
<button onclick="filter('pos')">正号</button>
<button onclick="filter('neg')">负号</button>
<span class="count" id="cnt"></span>
</div>
<div class="grid" id="grid"></div>
<div class="panel" id="detail"></div>
<div class="note">
形态编码完备性：78 个缠绕形态反向重建可 79/79 逐项精确回到纯 GKZ 的 y₁₁₁（Fraction 相等），
覆盖塔几何级数恒等式经 sympy 验证，负控制（破坏任一形态权重）被检出。
"缠绕形态"指 BPS 曲线的类与覆盖结构，不是模空间全局拓扑。
</div>
</div>
<script>
const DATA = __DATA__;
const grid = document.getElementById('grid');
const detail = document.getElementById('detail');
let sel = null;
function fmt(n){
  const a=Math.abs(n);
  if(a>=1e12) return (n/1e12).toFixed(2)+'T';
  if(a>=1e8) return (n/1e8).toFixed(2)+'亿';
  if(a>=1e4) return (n/1e4).toFixed(1)+'万';
  return String(n);
}
function colorOf(n){
  const t=Math.min(1,Math.log10(Math.abs(n)+1)/15);
  return n<0 ? `rgba(46,204,113,${0.15+t*0.7})` : `rgba(255,90,95,${0.15+t*0.7})`;
}
function render(list){
  grid.innerHTML='';
  list.forEach(m=>{
    const [j,k]=m.bidegree;
    const d=document.createElement('div');
    d.className='cell'+((sel&&sel.bidegree[0]===j&&sel.bidegree[1]===k)?' sel':'');
    d.style.background=colorOf(m.instanton_number);
    d.innerHTML=`<div class="bd">${j},${k}</div><div class="vl">${fmt(m.instanton_number)}</div>`+
      `<div class="sign" style="color:${m.instanton_number<0?'var(--neg)':'var(--pos)'}">${m.instanton_number<0?'−':'+'}</div>`;
    d.onclick=()=>{sel=m;render(list);show(m);};
    grid.appendChild(d);
  });
  document.getElementById('cnt').textContent='显示 '+list.length+' / '+DATA.length+' 个形态';
}
function show(m){
  const [j,k]=m.bidegree;
  const tw=m.tensor_weights;
  const tower=m.covering_tower.map(t=>`<div><span class="m">m=${t.m}</span> → 覆盖类 ${t.class[0]},${t.class[1]} &nbsp; ${t.monomial}</div>`).join('');
  detail.innerHTML=`
    <h2>n<sub>${j},${k}</sub> = <span style="color:${m.instanton_number<0?'var(--neg)':'var(--pos)'}">${m.instanton_number.toLocaleString()}</span></h2>
    <div>
      <span class="tag">${m.curve_class}</span>
      <span class="tag">${m.kähler_volume}</span>
      <span class="tag">符号：${m.sign}</span>
    </div>
    <div class="big">缠绕形态 = 曲线类 + 张量权重 + m 重覆盖塔</div>
    <div class="sec"><h3>① 格点 / 缠绕体积</h3>
      <div class="formula">[C] = ${j}[C₁] + ${k}[C₂] &nbsp;⇒&nbsp; Vol(C) = ${j}·t₁ + ${k}·t₂</div>
    </div>
    <div class="sec"><h3>② 张量权重四元组（四个 Yukawa 分量的耦合强度）</h3>
      <div class="wrow">
        <div class="wbox"><div class="k">C₁₁₁ : j³</div><div class="v">${tw.C111}</div></div>
        <div class="wbox"><div class="k">C₁₁₂ : j²k</div><div class="v">${tw.C112}</div></div>
        <div class="wbox"><div class="k">C₁₂₂ : jk²</div><div class="v">${tw.C122}</div></div>
        <div class="wbox"><div class="k">C₂₂₂ : k³</div><div class="v">${tw.C222}</div></div>
      </div>
    </div>
    <div class="sec"><h3>③ m 重覆盖塔 &nbsp; Q/(1−Q) = Σ<sub>m≥1</sub> q₁<sup>jm</sup>q₂<sup>km</sup></h3>
      <div class="formula">${m.lambert_block}</div>
      <div class="tower" style="margin-top:8px">${tower}</div>
    </div>
    <div class="sec"><h3>Yukawa 贡献</h3>
      <div class="formula">${m.yukawa_contribution}</div>
    </div>`;
}
function filter(kind){
  const f=DATA.filter(m=>{
    const [j,k]=m.bidegree;
    if(kind==='new') return j+k>=8;
    if(kind==='k0') return k===0;
    if(kind==='pos') return m.instanton_number>0;
    if(kind==='neg') return m.instanton_number<0;
    return true;
  });
  render(f);
}
render(DATA);
show(DATA.find(m=>m.bidegree[0]===1&&m.bidegree[1]===1)||DATA[0]);
</script>
</body>
</html>
"""

html = TPL.replace("__DATA__", DATA_JSON)
for name in ("缠绕形态图谱.html", "wrapping_morphology.html"):
    for d in (ROOT, os.path.join(ROOT, "zh"), os.path.join(ROOT, "en")):
        p = os.path.join(d, name)
        with open(p, "w", encoding="utf-8") as f:
            f.write(html)
        print("wrote", p, len(html))
