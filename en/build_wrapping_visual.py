#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""build_wrapping_visual.py — Render each instanton number as an actual geometric figure (not a table)

Data-driven visualization of wrapping morphologies:
  each n_{j,k} -> an (j,k)-type winding curve on the torus T² (j winds around the big circle, k around the small circle),
  plus the covering tower on the unwrapped period lattice and a tensor-weight radar chart.
Outputs self-contained HTML (data embedded; opens directly via file://) for screenshots/interaction.
"""
from __future__ import annotations
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "results2", "MORPHOLOGY_DATA.json")
OUT = os.path.join(HERE, "缠绕形态可视化.html")

with open(SRC, encoding="utf-8") as f:
    raw = json.load(f)

morphs = []
for m in raw["morphologies"]:
    j, k = m["bidegree"]
    morphs.append({
        "j": j, "k": k,
        "n": m["instanton_number"],
        "tw": [m["tensor_weights"]["C111"], m["tensor_weights"]["C112"],
               m["tensor_weights"]["C122"], m["tensor_weights"]["C222"]],
    })

DATA_JS = json.dumps(morphs, ensure_ascii=False, separators=(",", ":"))

HTML = r"""<!DOCTYPE html>
<html lang="zh-CN"><head><meta charset="utf-8">
<title>缠绕形态 · 几何可视化</title>
<style>
:root{--bg:#0b1020;--panel:#141c33;--fg:#e8eefc;--dim:#9fb0d0;--pos:#ff5a5f;--neg:#2ecc71;--acc:#7aa2ff;}
*{box-sizing:border-box}
body{margin:0;background:radial-gradient(1200px 700px at 20% -10%,#1b2650 0%,#0b1020 60%);color:var(--fg);
font-family:-apple-system,"PingFang SC","Microsoft YaHei",sans-serif;padding:26px 34px}
h1{font-size:25px;margin:0 0 4px;letter-spacing:.5px}
.sub{color:var(--dim);font-size:13px;margin-bottom:18px;line-height:1.7}
.wrap{display:grid;grid-template-columns:1.25fr 1fr;gap:18px;max-width:1680px}
.card{background:linear-gradient(160deg,#141d38,#0f1730);border:1px solid #26345c;border-radius:14px;
padding:16px 18px;box-shadow:0 10px 40px rgba(0,0,0,.35)}
.card h2{font-size:14px;margin:0 0 10px;color:var(--acc);font-weight:600}
.card .cap{font-size:11px;color:var(--dim);margin-top:8px;line-height:1.6}
canvas{display:block;width:100%}
.sel{display:flex;flex-wrap:wrap;gap:7px;margin:14px 0 18px;max-width:1680px}
.sel button{background:#182242;color:var(--dim);border:1px solid #2c3a63;border-radius:8px;
padding:7px 11px;font-size:12px;cursor:pointer;transition:.15s}
.sel button:hover{border-color:var(--acc);color:var(--fg)}
.sel button.on{background:var(--acc);color:#0b1020;border-color:var(--acc);font-weight:700}
.bottom{display:grid;grid-template-columns:1fr 1fr;gap:18px;max-width:1680px;margin-top:18px}
.big{font-size:15px;color:var(--fg);font-weight:600}
.badge{display:inline-block;background:#1d2a52;border:1px solid #30416f;border-radius:6px;
padding:2px 8px;font-size:11px;color:var(--dim);margin-left:8px}
</style></head><body>
<h1>缠绕形态 · 几何可视化 <span class="badge">BPS 曲线 (j,k) 类</span></h1>
<div class="sub">每个瞬子数 n<sub>j,k</sub> 计数一条 BPS 曲线；它在环面 T² 上是一条沿大圆绕 <b>j</b> 圈、沿小圆绕 <b>k</b> 圈的闭合缠绕曲线。点选下面的形态查看其几何。</div>
<div class="sel" id="sel"></div>
<div class="wrap">
  <div class="card"><h2>① 环面缠绕曲线 T² · (j,k)-curve</h2>
    <canvas id="torus" width="820" height="620"></canvas>
    <div class="cap">曲线参数 θ=jt, φ=kt（t∈[0,2π]），颜色随深度变化体现前后遮挡。<b>j</b>=绕大圆次数，<b>k</b>=绕小圆次数。</div>
  </div>
  <div class="card"><h2>② 展开周期格 · 覆盖塔 m=1..4</h2>
    <canvas id="lattice" width="640" height="620"></canvas>
    <div class="cap">展开平面上的直线 [C]=j[C₁]+k[C₂]；同色系四段为原始曲线 + m 重覆盖 Q/(1−Q)=Σq₁<sup>jm</sup>q₂<sup>km</sup>。</div>
  </div>
</div>
<div class="bottom">
  <div class="card"><h2>③ 张量权重四元组（四个 Yukawa 分量耦合强度）</h2>
    <canvas id="radar" width="640" height="360"></canvas>
    <div class="cap">(j³, j²k, jk², k³) 归一化到 [0,1]，决定该曲线在 C₁₁₁/C₁₁₂/C₁₂₂/C₂₂₂ 中的耦合。</div>
  </div>
  <div class="card"><h2>④ 缠绕不变量</h2>
    <canvas id="info" width="640" height="360"></canvas>
  </div>
</div>
<script>
const DATA=__DATA__;
let cur=DATA[0];
const sel=document.getElementById('sel');
const picks=[[1,7],[4,4],[8,8],[1,1],[2,0],[5,3],[7,5],[10,2]];
picks.forEach(([j,k])=>{
  const m=DATA.find(x=>x.j===j&&x.k===k);
  if(!m) return;
  const b=document.createElement('button');
  b.textContent='('+j+','+k+')'; b.dataset.key=j+','+k;
  b.onclick=()=>{cur=m;document.querySelectorAll('#sel button').forEach(x=>x.classList.remove('on'));b.classList.add('on');drawAll();};
  sel.appendChild(b);
});
if(sel.children.length) sel.children[0].classList.add('on');
function fmt(n){const a=Math.abs(n);return (n<0?'-':'')+(a>=1e12?(a/1e12).toFixed(2)+'T':a>=1e8?(a/1e8).toFixed(2)+'亿':a>=1e4?(a/1e4).toFixed(1)+'万':String(a));}

function drawTorus(){
  const c=document.getElementById('torus'),x=c.getContext('2d'),W=c.width,H=c.height;
  x.clearRect(0,0,W,H);
  const cx=W/2,cy=H/2+10,R=Math.min(W,H)*0.34,r=R*0.40,a=0.52;
  const proj=(th,ph)=>{
    const X=(R+r*Math.cos(ph))*Math.cos(th);
    const Y=(R+r*Math.cos(ph))*Math.sin(th);
    const Z=r*Math.sin(ph);
    return [cx+X, cy-(Z*Math.cos(a)-Y*Math.sin(a)), (Y*Math.cos(a)+Z*Math.sin(a))];
  };
  // torus wireframe
  x.lineWidth=1;
  for(let i=0;i<26;i++){
    const th=i/26*2*Math.PI; x.beginPath();
    for(let t=0;t<=64;t++){const ph=t/64*2*Math.PI;const p=proj(th,ph);t?x.lineTo(p[0],p[1]):x.moveTo(p[0],p[1]);}
    x.strokeStyle='rgba(120,150,220,0.10)';x.stroke();
  }
  for(let i=0;i<13;i++){
    const ph=i/13*2*Math.PI;x.beginPath();
    for(let t=0;t<=96;t++){const th=t/96*2*Math.PI;const p=proj(th,ph);t?x.lineTo(p[0],p[1]):x.moveTo(p[0],p[1]);}
    x.strokeStyle='rgba(120,150,220,0.13)';x.stroke();
  }
  // (j,k) curve, depth-coloured segments
  const j=cur.j,k=cur.k,N=5200,pts=[];
  for(let i=0;i<=N;i++){const t=i/N*2*Math.PI;pts.push(proj(j*t,k*t));}
  x.lineWidth=2.6;x.lineCap='round';
  for(let i=1;i<pts.length;i++){
    const d=pts[i][2],lo=-r,hi=r,tt=(d-lo)/(hi-lo);
    const g=Math.max(0,Math.min(1,tt));
    x.strokeStyle=`rgba(${90+165*g},${170-70*g},${255-120*g},${0.35+0.65*g})`;
    x.beginPath();x.moveTo(pts[i-1][0],pts[i-1][1]);x.lineTo(pts[i][0],pts[i][1]);x.stroke();
  }
  x.fillStyle='#e8eefc';x.font='bold 15px sans-serif';
  x.fillText('('+j+','+k+')-curve',18,26);
  x.fillStyle='#9fb0d0';x.font='12px sans-serif';
  x.fillText('θ = '+j+'t ,  φ = '+k+'t',18,46);
}
function drawLattice(){
  const c=document.getElementById('lattice'),x=c.getContext('2d'),W=c.width,H=c.height;
  x.clearRect(0,0,W,H);
  const j=cur.j,k=cur.k;
  const maxX=j*4+1,maxY=k*4+1,pad=26;
  const s=Math.min((W-2*pad)/maxX,(H-2*pad)/maxY);
  const ox=pad,oy=H-pad;
  const P=(a,b)=>[ox+a*s,oy-b*s];
  x.lineWidth=1;
  for(let a=0;a<=maxX;a++){const p=P(a,0),q=P(a,maxY);x.strokeStyle='rgba(120,150,220,0.09)';x.beginPath();x.moveTo(p[0],p[1]);x.lineTo(q[0],q[1]);x.stroke();}
  for(let b=0;b<=maxY;b++){const p=P(0,b),q=P(maxX,b);x.strokeStyle='rgba(120,150,220,0.09)';x.beginPath();x.moveTo(p[0],p[1]);x.lineTo(q[0],q[1]);x.stroke();}
  const cols=['#ff5a5f','#ffb45a','#7ee787','#7aa2ff'];
  for(let m=1;m<=4;m++){
    const p=P(j*(m-1),k*(m-1)),q=P(j*m,k*m);
    x.strokeStyle=cols[m-1];x.lineWidth=m===1?3.4:3.4-(m-1)*0.5;
    x.beginPath();x.moveTo(p[0],p[1]);x.lineTo(q[0],q[1]);x.stroke();
    const e=P(j*m,k*m);x.fillStyle=cols[m-1];x.beginPath();x.arc(e[0],e[1],4,0,7);x.fill();
    x.font='11px sans-serif';x.fillText('m='+m,e[0]+6,e[1]-4);
  }
  x.fillStyle='#e8eefc';x.font='bold 14px sans-serif';x.fillText('[C] = '+j+'[C₁] + '+k+'[C₂]',16,24);
  x.fillStyle='#9fb0d0';x.font='11px sans-serif';x.fillText('格点 (j,k) → 缠绕体积 '+j+'t₁ + '+k+'t₂',16,42);
}
function drawRadar(){
  const c=document.getElementById('radar'),x=c.getContext('2d'),W=c.width,H=c.height;
  x.clearRect(0,0,W,H);
  const cx=W/2,cy=H/2+6,R=Math.min(W,H)*0.36,tw=cur.tw,mx=Math.max(...tw);
  const lab=['C₁₁₁ : j³','C₁₁₂ : j²k','C₁₂₂ : jk²','C₂₂₂ : k³'];
  for(let lev=1;lev<=4;lev++){
    x.beginPath();
    for(let i=0;i<4;i++){const a=-Math.PI/2+i*Math.PI/2,rr=R*lev/4;
      const px=cx+rr*Math.cos(a),py=cy+rr*Math.sin(a);i?x.lineTo(px,py):x.moveTo(px,py);}
    x.closePath();x.strokeStyle='rgba(120,150,220,0.16)';x.lineWidth=1;x.stroke();
  }
  for(let i=0;i<4;i++){
    const a=-Math.PI/2+i*Math.PI/2;
    x.beginPath();x.moveTo(cx,cy);x.lineTo(cx+R*Math.cos(a),cy+R*Math.sin(a));
    x.strokeStyle='rgba(120,150,220,0.22)';x.stroke();
    x.fillStyle='#9fb0d0';x.font='12px sans-serif';x.textAlign='middle';
    x.fillText(lab[i],cx+(R+30)*Math.cos(a),cy+(R+26)*Math.sin(a)+4);
  }
  x.beginPath();
  for(let i=0;i<4;i++){const a=-Math.PI/2+i*Math.PI/2,rr=R*tw[i]/mx;
    const px=cx+rr*Math.cos(a),py=cy+rr*Math.sin(a);i?x.lineTo(px,py):x.moveTo(px,py);}
  x.closePath();x.fillStyle='rgba(122,162,255,0.28)';x.fill();
  x.strokeStyle='#7aa2ff';x.lineWidth=2.2;x.stroke();
  for(let i=0;i<4;i++){
    const a=-Math.PI/2+i*Math.PI/2,rr=R*tw[i]/mx;
    x.beginPath();x.arc(cx+rr*Math.cos(a),cy+rr*Math.sin(a),3.5,0,7);x.fillStyle='#e8eefc';x.fill();
  }
  x.textAlign='left';x.fillStyle='#e8eefc';x.font='bold 13px sans-serif';
  x.fillText('('+tw.join(', ')+')',14,24);
}
function drawInfo(){
  const c=document.getElementById('info'),x=c.getContext('2d'),W=c.width,H=c.height;
  x.clearRect(0,0,W,H);
  const j=cur.j,k=cur.k,n=cur.n;
  const rows=[
    ['BPS 曲线类','[C] = '+j+'[C₁] + '+k+'[C₂]'],
    ['缠绕数 (绕大圆,绕小圆)','('+j+', '+k+')'],
    ['缠绕体积','Vol = '+j+'·t₁ + '+k+'·t₂'],
    ['瞬子数 n₍j,k₎',fmt(n)],
    ['符号',n<0?'负 (negative)':'正 (positive)'],
    ['覆盖塔','Q/(1−Q) = Σₘ q₁^('+j+'m) q₂^('+k+'m)'],
    ['Yukawa 耦合','Σ n₍j,k₎·(j³,j²k,jk²,k³)·Lambert'],
  ];
  x.font='14px sans-serif';
  rows.forEach((r,i)=>{
    const y=34+i*42;
    x.fillStyle='#9fb0d0';x.fillText(r[0],20,y);
    x.fillStyle=r[0].startsWith('瞬子')?(n<0?'#2ecc71':'#ff5a5f'):'#e8eefc';
    x.font='bold 14px sans-serif';x.fillText(r[1],20,y+18);x.font='14px sans-serif';
  });
}
function drawAll(){drawTorus();drawLattice();drawRadar();drawInfo();}
drawAll();
</script></body></html>"""

with open(OUT, "w", encoding="utf-8") as f:
    f.write(HTML.replace("__DATA__", DATA_JS))

print("wrote", OUT, os.path.getsize(OUT), "bytes;", len(morphs), "morphologies embedded")
