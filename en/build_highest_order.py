#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""build_highest_order.py — geometric visualization of the highest-order instantons (j+k=15)

The highest order = the curve class with the largest j+k in the solver with dmax=15.
Main display: n_{12,3} (largest value at this order, 33 digits) — the torus (12,3)
wrapping curve.
Mathematical detail: gcd(12,3)=3 => the (12,3) class = the 3-fold covering tower of
the primitive (4,1) curve, which directly displays the covering structure. All 8 curve
classes at this order are listed below.
The data comes from the pure GKZ solver sr_exact_solver and is reproducible.
"""
from __future__ import annotations
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sr_exact_solver as S

N, DMAX = 18, 15
n, _ = S.solve_and_certify(N=N, dmax=DMAX)

# All curve classes at the highest order j+k = DMAX (sorted by decreasing j)
top = sorted([x for x in n if x[0] + x[1] == DMAX],
             key=lambda x: -x[0])
series = []
for (j, k) in top:
    nv = int(n[(j, k)])
    import math
    g = math.gcd(j, k)
    series.append({
        "j": j, "k": k, "n": nv, "nstr": format(nv, ","),
        "digits": len(str(abs(nv))),
        "g": g, "pj": j // g, "pk": k // g,
    })

# Main display: the one with the largest |n|
main = max(series, key=lambda s: abs(s["n"]))
DATA_JS = json.dumps({"series": series, "main": main, "DMAX": DMAX},
                     ensure_ascii=False, separators=(",", ":"))

HTML = r"""<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8">
<title>最高阶瞬子 (j+k=15)</title>
<style>
:root{--bg:#0b1020;--fg:#e8eefc;--dim:#9fb0d0;--pos:#ff5a5f;--neg:#2ecc71;--acc:#7aa2ff}
*{box-sizing:border-box}
body{margin:0;background:radial-gradient(1200px 700px at 20% -10%,#1b2650 0%,#0b1020 60%);color:var(--fg);
font-family:-apple-system,"PingFang SC","Microsoft YaHei",sans-serif;padding:24px 32px}
h1{font-size:24px;margin:0 0 4px}
.sub{color:var(--dim);font-size:13px;margin-bottom:16px;line-height:1.7}
.wrap{display:grid;grid-template-columns:1.5fr 1fr;gap:18px;max-width:1720px}
.card{background:linear-gradient(160deg,#141d38,#0f1730);border:1px solid #26345c;border-radius:14px;padding:16px 18px}
.card h2{font-size:14px;margin:0 0 10px;color:var(--acc)}
canvas{display:block;width:100%}
.big{font-size:20px;font-weight:700;margin:8px 0;word-break:break-all}
.kv{display:flex;justify-content:space-between;border-bottom:1px solid #233059;padding:6px 0;font-size:13px}
.kv b{color:var(--fg)}
.expl{font-size:12px;color:var(--dim);line-height:1.8;margin-top:12px}
.grid{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;max-width:1720px;margin-top:18px}
.tile{background:linear-gradient(160deg,#141d38,#0f1730);border:1px solid #26345c;border-radius:12px;padding:10px;text-align:center}
.tile.on{border-color:var(--acc);box-shadow:0 0 0 1px var(--acc)}
.tile canvas{width:100%}
.tile .nm{font-size:12px;color:var(--fg);font-weight:600;margin-top:4px}
.tile .nv{font-size:11px;color:var(--dim);margin-top:3px;word-break:break-all}
.cap{font-size:11px;color:var(--dim);margin-top:8px;line-height:1.6}
</style></head><body>
<h1>最高阶瞬子 · j+k = 15 <span style="color:var(--dim);font-size:13px;font-weight:400">（求解上限 dmax=15）</span></h1>
<div class="sub">阶数 = 缠绕总度数 j+k。最高阶 j+k=15 有 8 个曲线类；主图为其中瞬子数最大的 <b id="maintag"></b>。
瞬间数达 10³³ 量级——无法逐条画曲线，画的是它的<b>缠绕形态</b>（环面曲线）+ 数值规模。</div>
<div class="wrap">
  <div class="card"><h2 id="ttl">环面缠绕曲线</h2>
    <canvas id="cv" width="1000" height="720"></canvas>
    <div class="cap" id="cap"></div>
  </div>
  <div class="card">
    <h2>这个最高阶瞬子</h2>
    <div class="big" id="bignum"></div>
    <div class="kv"><span>缠绕类</span><b id="kcls"></b></div>
    <div class="kv"><span>阶数 j+k</span><b id="korder"></b></div>
    <div class="kv"><span>|n| 位数</span><b id="kdig"></b></div>
    <div class="kv"><span>本原缠绕 / 覆盖重数</span><b id="kprim"></b></div>
    <div class="kv"><span>符号</span><b id="ksgn"></b></div>
    <div class="expl" id="expl"></div>
  </div>
</div>
<div class="grid" id="grid"></div>
<script>
const D=__DATA__,S=D.series;let main=D.main,cur=main;
document.getElementById('maintag').textContent='n₍'+main.j+','+main.k+'₎';

function torus(c,W,H,j,k){
  const x=c.getContext('2d');x.clearRect(0,0,W,H);
  const cx=W/2,cy=H/2+6,R=Math.min(W,H)*0.34,r=R*0.40,a=0.5;
  const P=(th,ph)=>{const X=(R+r*Math.cos(ph))*Math.cos(th),Y=(R+r*Math.cos(ph))*Math.sin(th),Z=r*Math.sin(ph);
    return [cx+X,cy-(Z*Math.cos(a)-Y*Math.sin(a))];};
  x.lineWidth=1;
  for(let i=0;i<16;i++){const th=i/16*2*Math.PI;x.beginPath();
    for(let t=0;t<=40;t++){const p=P(th,t/40*2*Math.PI);t?x.lineTo(p[0],p[1]):x.moveTo(p[0],p[1]);}
    x.strokeStyle='rgba(120,150,220,0.07)';x.stroke();}
  const g=gcd(j,k),pj=j/g,pk=k/g;
  const N=9000,pts=[];
  for(let i=0;i<=N;i++){const t=i/N*2*Math.PI;pts.push(P(j*t,k*t));}
  x.lineWidth=1.1;x.lineCap='round';
  for(let i=1;i<pts.length;i++){
    const seg=Math.floor((i/N)*g)%2;
    x.strokeStyle=seg? 'rgba(122,162,255,0.85)':'rgba(255,140,90,0.85)';
    x.beginPath();x.moveTo(pts[i-1][0],pts[i-1][1]);x.lineTo(pts[i][0],pts[i][1]);x.stroke();
  }
  x.fillStyle='#e8eefc';x.font='bold 15px sans-serif';x.fillText('('+j+','+k+') 缠绕',14,24);
}
function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}

function drawBig(){
  const c=document.getElementById('cv');
  torus(c,c.width,c.height,cur.j,cur.k);
  const neg=cur.n<0;
  document.getElementById('ttl').textContent='('+cur.j+','+cur.k+') 类 · 环面缠绕曲线';
  document.getElementById('bignum').innerHTML='n<sub>('+cur.j+','+cur.k+')</sub> = <span style="color:'+(neg?'#2ecc71':'#ff5a5f')+';font-size:15px">'+cur.nstr+'</span>';
  document.getElementById('kcls').textContent='['+cur.j+'C₁ + '+cur.k+'C₂]';
  document.getElementById('korder').textContent=cur.j+'+'+cur.k+' = '+D.DMAX+'（最高阶）';
  document.getElementById('kdig').textContent=cur.digits+' 位十进制';
  document.getElementById('kprim').textContent='('+cur.pj+','+cur.pk+') × '+cur.g+' 重';
  document.getElementById('ksgn').textContent=neg?'负（BPS 符号相反）':'正';
  const g=cur.g;
  document.getElementById('cap').innerHTML='曲线参数 θ='+cur.j+'t, φ='+cur.k+'t。'+
    (g>1? '因 gcd('+cur.j+','+cur.k+')='+g+'，这一类 = 本原 ('+cur.pj+','+cur.pk+') 曲线的 '+g+' 重覆盖塔；橙/蓝交替段标出各覆盖层。':'本原曲线（gcd=1），单一闭合缠绕。')+
    ' 数值 '+cur.digits+' 位，代表该类上 '+Math.abs(cur.n).toExponential(3)+' 条 BPS 曲线。';
  document.getElementById('expl').innerHTML=
    '<b>什么叫最高阶</b>：阶数 = j+k（曲线缠绕总度数）。求解到 dmax=15，故 j+k=15 是最高阶，共 8 类。'+
    '<br><b>这条有多大</b>：'+cur.nstr+'，'+cur.digits+' 位数字；物理上表示这一类里有这么多条（有符号）BPS 曲线。'+
    '<br><b>覆盖结构</b>：gcd('+cur.j+','+cur.k+')='+g+' ⇒ 由本原 ('+cur.pj+','+cur.pk+') 经 '+g+' 重覆盖生成，环面上橙/蓝交替段即为各覆盖层。';
}

const grid=document.getElementById('grid');
S.forEach(s=>{
  const t=document.createElement('div');t.className='tile'+(s===main?' on':'');
  const cv=document.createElement('canvas');cv.width=230;cv.height=150;t.appendChild(cv);
  torus(cv,cv.width,cv.height,s.j,s.k);
  const nm=document.createElement('div');nm.className='nm';nm.textContent='('+s.j+','+s.k+') n'+s.digits+'位';t.appendChild(nm);
  const nv=document.createElement('div');nv.className='nv';nv.textContent=(s.n<0?'−':'+')+Math.abs(s.n).toExponential(2);t.appendChild(nv);
  t.onclick=()=>{cur=s;document.querySelectorAll('.tile').forEach(e=>e.classList.remove('on'));t.classList.add('on');drawBig();};
  grid.appendChild(t);
});
drawBig();
</script></body></html>"""

OUT = os.path.join(HERE, "最高阶瞬子可视化.html")
with open(OUT, "w", encoding="utf-8") as f:
    f.write(HTML.replace("__DATA__", DATA_JS))
print("wrote", OUT, os.path.getsize(OUT), "bytes; main (j,k,n)=",
      (main["j"], main["k"], main["n"]), "top classes=", len(series))
