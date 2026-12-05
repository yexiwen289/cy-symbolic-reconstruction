#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""build_bps_curves.py — visualize what the instanton number n_{j,k} actually counts: 540 BPS curves

Conceptual clarification:
  The "types" of wrapping morphologies = the number of (j,k) lattice points (92 / 120) -- one morphology per lattice point.
  The instanton number n_{j,k} = the number of BPS curves on that morphology (signed count).
  n_{1,0}=540 => there are 540 curve instances in the single morphology (1,0).
  This visualization draws each of these instances on the torus: same wrapping class, different moduli positions/phases.

Data are read from sr_exact_solver (pure GKZ solver), the true n_{j,k}.
"""
from __future__ import annotations
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
import sys
sys.path.insert(0, HERE)
import sr_exact_solver as S

n, _ = S.solve_and_certify(N=18, dmax=8)

PRESETS = [
    (1, 0), (2, 0), (1, 1), (1, 2), (2, 1), (1, 3), (3, 0), (2, 2),
]
series = []
for (j, k) in PRESETS:
    nv = n.get((j, k))
    if nv is None:
        continue
    series.append({"j": j, "k": k, "n": int(nv)})

DATA_JS = json.dumps(series, ensure_ascii=False, separators=(",", ":"))
FIRST = series[0]

HTML = r"""<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8">
<title>BPS 曲线族 · 540 条</title>
<style>
:root{--bg:#0b1020;--fg:#e8eefc;--dim:#9fb0d0;--pos:#ff5a5f;--neg:#2ecc71;--acc:#7aa2ff}
*{box-sizing:border-box}
body{margin:0;background:radial-gradient(1200px 700px at 20% -10%,#1b2650 0%,#0b1020 60%);color:var(--fg);
font-family:-apple-system,"PingFang SC","Microsoft YaHei",sans-serif;padding:24px 32px}
h1{font-size:24px;margin:0 0 4px}
.sub{color:var(--dim);font-size:13px;margin-bottom:14px;line-height:1.7}
.wrap{display:grid;grid-template-columns:1.5fr 1fr;gap:18px;max-width:1700px}
.card{background:linear-gradient(160deg,#141d38,#0f1730);border:1px solid #26345c;border-radius:14px;padding:16px 18px}
.card h2{font-size:14px;margin:0 0 10px;color:var(--acc)}
canvas{display:block;width:100%}
.sel{display:flex;flex-wrap:wrap;gap:8px;margin:14px 0;max-width:1700px}
.sel button{background:#182242;color:var(--dim);border:1px solid #2c3a63;border-radius:8px;padding:8px 12px;font-size:12px;cursor:pointer}
.sel button.on{background:var(--acc);color:#0b1020;font-weight:700;border-color:var(--acc)}
.big{font-size:22px;font-weight:700;margin:6px 0}
.expl{font-size:12px;color:var(--dim);line-height:1.8;margin-top:10px}
.kv{display:flex;justify-content:space-between;border-bottom:1px solid #233059;padding:7px 0;font-size:13px}
.kv b{color:var(--fg)}
.cap{font-size:11px;color:var(--dim);margin-top:8px;line-height:1.6}
</style></head><body>
<h1>BPS 曲线族 · 瞬子数到底在数什么</h1>
<div class="sub">缠绕形态的<b>种类</b>由格点 (j,k) 决定（92 种）；而瞬子数 n₍j,k₎ 是<b>这一类里曲线的条数</b>。
n₍1,0₎=540 表示 (1,0) 这一种形态里塞了 <b>540 条</b> BPS 曲线——下面把它们逐条画出来。</div>
<div class="sel" id="sel"></div>
<div class="wrap">
  <div class="card"><h2 id="ttl">环面上的 BPS 曲线族（上：环面 · 下：展开后可数）</h2>
    <canvas id="cv" width="1000" height="980"></canvas>
    <div class="cap">上：540 条 (1,0) 曲线铺满环面。下：把环面沿小圆剪开摊平，540 条变成 540 条平行线，可逐条数。色相随序号渐变；负瞬子数用冷色系。</div>
  </div>
  <div class="card">
    <h2>这个数是什么</h2>
    <div class="big" id="bignum"></div>
    <div class="kv"><span>缠绕类</span><b id="kcls"></b></div>
    <div class="kv"><span>缠绕形态种类</span><b>1 种（由 (j,k) 决定）</b></div>
    <div class="kv"><span>该类曲线条数 |n|</span><b id="kcnt"></b></div>
    <div class="kv"><span>符号</span><b id="ksgn"></b></div>
    <div class="kv"><span>环面缠绕</span><b id="kwind"></b></div>
    <div class="expl" id="expl"></div>
  </div>
</div>
<script>
const S=__DATA__;let cur=S[0];
const sel=document.getElementById('sel');
S.forEach((s,i)=>{const b=document.createElement('button');
  b.textContent='('+s.j+','+s.k+') n='+s.n.toLocaleString();
  if(i===0)b.className='on';
  b.onclick=()=>{cur=s;[].forEach.call(sel.children,x=>x.classList.remove('on'));b.classList.add('on');draw();};
  sel.appendChild(b);});
const cv=document.getElementById('cv'),x=cv.getContext('2d');
function hsl(h,a){return 'hsla('+h+',85%,62%,'+a+')';}
function draw(){
  const W=cv.width,H=cv.height,j=cur.j,k=cur.k,nv=cur.n,cnt=Math.abs(nv),neg=nv<0;
  x.clearRect(0,0,W,H);
  const cx=W/2,cy=H/2+10,R=Math.min(W,H)*0.33,r=R*0.40,alpha=0.48;
  const proj=(th,ph)=>{const X=(R+r*Math.cos(ph))*Math.cos(th),Y=(R+r*Math.cos(ph))*Math.sin(th),Z=r*Math.sin(ph);
    return [cx+X*1.0, cy-(Z*Math.cos(alpha)-Y*Math.sin(alpha))*1.0];};
  // wireframe
  x.lineWidth=1;
  for(let i=0;i<18;i++){const th=i/18*2*Math.PI;x.beginPath();
    for(let t=0;t<=48;t++){const p=proj(th,t/48*2*Math.PI);t?x.lineTo(p[0],p[1]):x.moveTo(p[0],p[1]);}
    x.strokeStyle='rgba(120,150,220,0.07)';x.stroke();}
  // 曲线族：画 min(cnt,上限) 条，相位遍历
  const CAP=1500, drawn=Math.min(cnt,CAP);
  const baseHue=neg?170:355;
  for(let a=0;a<drawn;a++){
    const s2=a/drawn*2*Math.PI;            // 小圆方向相位（区分曲线）
    const s1=(a%17)/17*2*Math.PI*0.15;     // 大圆方向微扰
    const hue=(baseHue + a/drawn*90)%360;
    x.beginPath();
    const STEPS=120;
    for(let t=0;t<=STEPS;t++){
      const tt=t/STEPS*2*Math.PI;
      const th=j*tt+s1, ph=k*tt+s2;
      const p=proj(th,ph);
      t?x.lineTo(p[0],p[1]):x.moveTo(p[0],p[1]);
    }
    x.strokeStyle=hsl(hua(hue),drawn<=600?0.5:0.28);
    x.lineWidth=drawn<=600?1.5:0.9;x.stroke();
  }
  function hua(h){return h;}
  x.fillStyle='#e8eefc';x.font='bold 16px sans-serif';x.fillText('('+j+','+k+') 类 · '+cnt.toLocaleString()+' 条曲线',18,28);
  if(drawn<cnt){x.fillStyle='#ffb45a';x.font='13px sans-serif';
    x.fillText('展示 '+drawn.toLocaleString()+' 条（上限），实际 |n|='+cnt.toLocaleString(),18,50);}
  // 计数点阵：一个点 = 一条 BPS 曲线，把「540 条」变成可一眼看到的 540 个点
  const ux=60,uy=H-258,uw=W-120,uh=216;
  x.fillStyle='rgba(10,16,34,0.7)';x.fillRect(ux,uy,uw,uh);
  x.strokeStyle='rgba(120,150,220,0.25)';x.lineWidth=1;x.strokeRect(ux,uy,uw,uh);
  const dots=Math.min(cnt,540),cols=30,rows=Math.ceil(dots/cols);
  for(let a=0;a<dots;a++){
    const rr=Math.floor(a/cols),cc=a%cols;
    const px=ux+22+cc*(uw-44)/(cols-1), py=uy+18+rr*(uh-36)/(rows-1);
    const hue=(baseHue+a/dots*90)%360;
    x.fillStyle=hsl(hue,0.9);x.beginPath();x.arc(px,py,2.6,0,7);x.fill();
  }
  x.fillStyle='#e8eefc';x.font='bold 13px sans-serif';
  x.fillText('计数点阵：'+dots.toLocaleString()+' 个点 = '+dots.toLocaleString()+' 条 BPS 曲线（一格一条）',ux+8,uy-8);
  x.fillStyle='#9fb0d0';x.font='11px sans-serif';
  x.fillText('每个点代表 (1,0) 缠绕类里的一条曲线；540 个点排成 '+rows+' 行 × '+cols+' 列',ux+8,uy+uh+16);
  // 面板
  document.getElementById('bignum').innerHTML='n<sub>('+j+','+k+')</sub> = <span style="color:'+(neg?'#2ecc71':'#ff5a5f')+'">'+nv.toLocaleString()+'</span>';
  document.getElementById('kcls').textContent='['+j+'C₁ + '+k+'C₂]';
  document.getElementById('kcnt').textContent=cnt.toLocaleString()+' 条';
  document.getElementById('ksgn').textContent=neg?'负（取向/BPS 符号相反）':'正';
  document.getElementById('kwind').textContent='绕大圆 '+j+' 圈，绕小圆 '+k+' 圈';
  document.getElementById('expl').innerHTML=
    '<b>一句话</b>：'+(j===1&&k===0?'最低阶 (1,0) 类里恰好有 540 条有理曲线——这就是文献里的 540。':'这一类里有 '+cnt.toLocaleString()+' 条 BPS 曲线（有符号计数）。')+
    '<br><b>为什么图里只画 '+drawn.toLocaleString()+' 条</b>：高阶 |n| 达数十亿，无法逐条画，按上限采样；低阶 (1,0)=540 是完整 540 条。'+
    '<br><b>形态 vs 条数</b>：这些曲线缠绕形态完全相同（都是 ('+j+','+k+')），区别只是它们在模空间中的位置/相位——所以是「1 种形态，'+cnt.toLocaleString()+' 条实例」。';
}
draw();
</script></body></html>"""

OUT = os.path.join(HERE, "BPS曲线族.html")
with open(OUT, "w", encoding="utf-8") as f:
    f.write(HTML.replace("__DATA__", DATA_JS))
print("wrote", OUT, os.path.getsize(OUT), "bytes;", len(series), "presets; first n=", FIRST)
