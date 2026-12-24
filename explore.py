"""Generate a portable comparison of solver snapshots and published contours."""

import argparse
import base64
import csv
import json
from pathlib import Path

import matplotlib
import numpy as np

from analyze import CASES, REFERENCE, read_state


def pack(z):
    """Only the viewer uses quantized data. Preserve each frame's extrema."""
    lo, hi = float(z.min()), float(z.max())
    scale = 65535 / (hi - lo) if hi > lo else 0
    data = np.rint((z.astype(float) - lo) * scale).astype("<u2")
    return [lo, hi, base64.b64encode(data.tobytes()).decode("ascii")]


def collect(root):
    runs = {}
    for case in CASES:
        files = sorted((root / case).glob("state_*.csv"), key=lambda p: int(p.stem[6:]))
        if not files:
            continue
        frames = []
        for path in files:
            t, b, length, a = read_state(path)
            grid = (b, length, len(a["ne"]))
            if not frames:
                geometry = grid
                density = float(a["ne"].mean()) if t == 0 else None
            if grid != geometry or (frames and t <= frames[-1]["t"]):
                raise ValueError(f"Mixed snapshots or non-increasing times at {path}")
            fields = ["ne", "phi"] if case == "isothermal" else ["ne", "phi", "Te"]
            frames.append(dict(t=t, **{key: pack(a[key]) for key in fields}))
        runs[case] = dict(frames=frames, B=b, mm=length*1e3, n0=density, n=geometry[2], paper={})
    if not runs:
        raise SystemExit(f"No snapshots found in {root}/{{baseline,energy,isothermal}}")
    with np.load(REFERENCE / "maps.npz") as maps, (REFERENCE / "panels.csv").open() as f:
        for row in csv.DictReader(f):
            case, t, key = row["case"], int(float(row["t_us"])), row["field"]
            if case in runs:
                frame = runs[case]["paper"].setdefault(t, {})
                frame[key] = pack(maps[f"{case}_{t}_{key}"])
                frame[key + "_limits"] = [float(row["lo"]), float(row["hi"])]
    colors = matplotlib.colormaps["OrRd"](np.linspace(0, 1, 256), bytes=True)
    return {"runs": runs, "colors": colors[:, :3].tolist()}


PAGE = r"""<!DOCTYPE html>
<html lang="en">
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'">
<title>Hall2D · Plasma profiles</title>
<style>
:root{--ink:#122642;--muted:#475972;--teal:#007f76;--orange:#bc5018;--line:#ccd7df}
*{box-sizing:border-box}
body{margin:0;color:var(--ink);font:15px/1.45 system-ui,sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1230px;margin:auto;padding:28px 4vw}
header,.row,.switch,.view,.steps,.heading,.key{display:flex;align-items:center;gap:12px}
header,.row,.heading{justify-content:space-between}
header{margin-bottom:18px;flex-wrap:wrap}
h1{margin:0;font-size:clamp(24px,3vw,32px);letter-spacing:-.035em;line-height:1.2}
h1 span{color:var(--teal)}
p{margin:6px 0 0;color:var(--muted)}
#grid{font-size:14px;text-align:right;color:var(--muted)}
button,select{border:1px solid var(--line);border-radius:6px;padding:8px 12px;background:white;color:var(--ink);
 font:inherit;font-size:14px;font-weight:550;cursor:pointer}
button:hover{background:#eaf5f5}
button[aria-pressed=true]{color:white;background:var(--ink);border-color:var(--ink)}
button:disabled{opacity:.45;cursor:default}
input{accent-color:var(--teal);cursor:pointer}
select{padding-right:20px}
label{color:var(--muted);font-size:14px}
.row{flex-wrap:wrap;padding:13px 0;border-block:1px solid var(--line)}
.switch,.steps{gap:6px;flex-wrap:wrap}
.switch button span{font-size:12px;opacity:.8;margin-right:6px}
.when{border-top:none;background:#f4f7f9;padding:13px 12px}
#time{flex:1;min-width:75px}
#clock{font-size:20px;font-weight:650;min-width:83px}
.steps button{padding:5px 10px}
.steps span{color:var(--muted);font-size:13px;margin-right:3px}
#notice{min-height:24px;font-size:14px;font-weight:500;color:#954517}
.view{display:grid;grid-template-columns:1fr 1fr 1.57fr;gap:2%;align-items:start}
h2{font-size:16px;font-weight:640;margin:0}
.heading{flex-wrap:wrap;gap:5px;font-size:14px;min-height:38px;margin-bottom:5px}
.sim{color:var(--teal)}.ref{color:var(--orange)}
.map{position:relative;border:1px solid var(--line)}
.map:after{content:"";position:absolute;top:50%;width:100%;border-top:1px dashed #112136bf;box-shadow:0 1px #fff8}
canvas{width:100%;image-rendering:pixelated;display:block;aspect-ratio:1}
.key{font-size:13px;gap:14px}
.key span:before{display:inline-block;content:"";width:18px;border-top:3px solid;margin:0 6px 3px 0}
.key span.ref:before{border-top-style:dashed}
svg{display:block;width:100%;height:auto;font-size:14px;overflow:visible}
#slice{margin-top:5px}
#legend{grid-column:1/3;margin:8px 0 0}
#legend div{display:flex;justify-content:space-between;font-size:13px;color:var(--muted)}
#ramp{height:12px;border:1px solid #0001;margin-bottom:5px}
#probe{font-size:14px;color:var(--muted);display:flex;gap:12px;justify-content:space-between;flex-wrap:wrap}
#unit{font-weight:600;color:var(--ink)}
footer{font-size:13px;margin-top:24px;padding-top:10px;border-top:1px solid var(--line)}
@media(max-width:980px){
 main{padding:20px 3vw}.switch{font-size:13px}#grid{text-align:left}
 .view{grid-template-columns:1fr 1fr;gap:12px 3%}
 #chart{grid-area:3/1/4/3;max-width:540px;justify-self:center;width:100%}
 .map{max-width:350px;margin:auto}
}
@media(max-width:640px){
 .switch{display:grid;grid-template-columns:repeat(3,1fr);align-items:stretch;width:100%}
 .switch button{font-size:13px;padding:5px}.switch button span{display:block;margin:0}
 #jump{width:100%}#jump button{padding:5px 7px}
 .heading{font-size:13px;min-height:52px;flex-direction:column;align-items:start;justify-content:end}
 #legend div{flex-wrap:wrap;gap:3px}.heading h2{font-size:15px}
}
</style>
<main>
<header>
  <div><h1><span>Hall2D</span> &nbsp;Plasma profiles</h1>
  <p>Mansour &amp; Hara · AIAA 2021-3412 · Square Penning discharge</p></div>
  <div id="grid"></div>
</header>
<div class="row">
  <div class="switch" role="group" aria-label="Simulation case" id="cases">
    <button value="baseline"><span>Fig. 2</span>Baseline</button>
    <button value="energy"><span>Fig. 3</span>Energy equation</button>
    <button value="isothermal"><span>Fig. 4</span>Isothermal</button>
  </div>
  <label>Field &nbsp;<select id="field">
    <option value="ne">Electron density</option>
    <option value="phi">Potential</option>
    <option value="Te">Electron temperature</option>
  </select></label>
</div>
<div class="row when">
  <output id="clock" for="time"></output>
  <div class="steps"><button id="back" aria-label="Previous snapshot">−</button>
    <button id="next" aria-label="Next snapshot">+</button></div>
  <input type="range" id="time" aria-label="Simulation snapshot" min="0">
  <div class="steps" id="jump"></div>
</div>
<p id="notice" role="status"></p>
<section class="view">
  <div><div class="heading sim"><h2>Simulation</h2><b id="simtime"></b></div>
    <div class="map"><canvas id="solver" aria-label="Simulation map"></canvas></div></div>
  <div><div class="heading ref"><h2>Paper estimate</h2><b id="reftime"></b></div>
    <div class="map"><canvas id="paper" aria-label="Digitized paper map"></canvas></div></div>
  <div id="chart">
    <div class="heading"><h2>Horizontal midline</h2>
      <div class="key"><span class="sim">Simulation</span><span class="ref">Paper</span></div>
    </div>
    <svg id="slice" role="img" aria-label="Field profiles along y/L = 0.5" viewBox="0 0 460 275"></svg>
    <div id="probe" aria-live="polite"></div>
  </div>
  <div id="legend">
    <div id="ramp"></div><div id="ticks"></div>
    <div style="margin-top:8px"><span id="unit"></span>
      <label><input id="clip" type="checkbox"> Use paper limits for maps</label>
    </div>
  </div>
</section>
<footer>
  <p>Maps span the square from left to right (+x) and bottom to top (+y).
  The dashed line marks y/L = 0.5. Changing the map limits leaves the profiles unchanged.</p>
  <p>The paper’s color bands saturate at their limits. Densities in Figs. 3–4 have extra uncertainty
  because the panels and color bars use different palettes. No paper frames are interpolated in time.</p>
  <p>The box size, initial density and wall potential are modeling assumptions.
  This viewer stores each field with 16-bit precision for display. Use the CSVs for numerical analysis.</p>
</footer>
<noscript>Enable JavaScript to view the embedded simulation data.</noscript>
</main>
<script>
"use strict";
const {runs,colors}=__DATA__;
const el=id=>document.getElementById(id);
const units={ne:"Electron density (10¹⁵ m⁻³)",phi:"Potential (V)",Te:"Electron temperature (eV)"};
const fmt=x=>String(Number(x.toPrecision(4)));
const nearest=(values,t)=>values.reduce((a,b)=>Math.abs(b-t)<Math.abs(a-t)?b:a);
const slider=el("time"), field=el("field");
let run, published;
el("ramp").style.background="linear-gradient(90deg,"+colors.map(c=>"rgb("+c+")").join(",")+")";

function unpack([lo,hi,encoded]){
  const raw=atob(encoded);
  const z=new Float64Array(raw.length/2);
  for(let i=0;i<z.length;i++)
    z[i]=lo+(hi-lo)*(raw.charCodeAt(2*i)+256*raw.charCodeAt(2*i+1))/65535;
  return z;
}
function heatmap(canvas,z,[lo,hi]){
  const n=Math.sqrt(z.length);
  canvas.width=canvas.height=n;
  const ctx=canvas.getContext("2d"), img=ctx.createImageData(n,n);
  for(let y=0;y<n;y++) for(let x=0;x<n;x++){
    const s=Math.round(255*(z[(n-1-y)*n+x]-lo)/(hi-lo));
    const i=4*(y*n+x);
    img.data.set(colors[Math.max(0,Math.min(255,s))],i);
    img.data[i+3]=255;
  }
  ctx.putImageData(img,0,0);
}
function midline(z){
  const n=Math.sqrt(z.length), a=Math.floor((n-1)/2), b=Math.floor(n/2);
  return Array.from({length:n},(_,i)=>(z[a*n+i]+z[b*n+i])/2);
}
function profile(sim,ref,unit){
  const chart=el("slice");
  const lo=Math.min(...sim,...ref), hi=Math.max(...sim,...ref);
  const raw=(hi-lo)/5||.01, decade=10**Math.floor(Math.log10(raw));
  const step=decade*[1,1.5,2,2.5,3,4,5,7.5,10].find(v=>v*decade>=raw);
  const lower=Math.floor(lo/step), upper=Math.max(lower+1,Math.ceil(hi/step));
  const Y=v=>223-187*(v/step-lower)/(upper-lower);
  const X=x=>62+385*x;
  const text=(x,y,s,anchor="middle")=>`<text x="${x}" y="${y}" fill="#475972" text-anchor="${anchor}">${s}</text>`;
  let svg=text(62,16,unit,"start")+text(254,271,"x / L");
  for(let i=lower;i<=upper;i++){
    const v=i*step;
    svg+=`<path d="M62 ${Y(v)}H447" stroke="#d8e2e7"/>`;
    svg+=text(55,Y(v)+5,fmt(v),"end");
  }
  for(let i=0;i<=4;i++) svg+=text(X(i/4),244,i/4);
  for(const [a,color,dashes] of [[sim,"#007f76","none"],[ref,"#bc5018","6 4"]]){
    const pts=a.map((v,i)=>X((i+.5)/a.length)+","+Y(v)).join(" ");
    svg+=`<polyline points="${pts}" fill="none" stroke="${color}" stroke-width="2.5" stroke-dasharray="${dashes}"/>`;
  }
  chart.innerHTML=svg+'<path id="guide" stroke="#475972" stroke-dasharray="2 3"/>';
  function read(x){
    x=Math.max(0,Math.min(1,x));
    const value=a=>{
      const p=Math.max(0,Math.min(a.length-1,x*a.length-.5)), i=Math.floor(p);
      return fmt(a[i]+(p-i)*(a[Math.ceil(p)]-a[i]));
    };
    el("guide").setAttribute("d","M"+X(x)+" 36V223");
    el("probe").innerHTML=`<span>x/L = ${x.toFixed(3)}</span><b class="sim">Sim. ${value(sim)}</b><b class="ref">Paper ${value(ref)}</b>`;
  }
  read(.5);
  chart.onpointermove=e=>read(((e.clientX-chart.getBoundingClientRect().left)*460/chart.clientWidth-62)/385);
  chart.onpointerleave=()=>read(.5);
}
function draw(){
  const frame=run.frames[+slider.value], name=field.value;
  const t=frame.t, p=nearest(published,t), paper=run.paper[p];
  const a=frame[name], b=paper[name];
  const z=unpack(a), r=unpack(b);
  const limits=el("clip").checked ? paper[name+"_limits"] : [Math.min(a[0],b[0]),Math.max(a[1],b[1])];
  if(limits[0]===limits[1]){limits[0]-=.01;limits[1]+=.01}
  el("clock").textContent=el("simtime").textContent=fmt(t)+" μs";
  slider.setAttribute("aria-valuetext",el("clock").textContent);
  el("reftime").textContent=fmt(p)+" μs";
  el("notice").textContent=p===t?"":`Different times shown. The nearest paper snapshot is at ${p} μs.`;
  el("back").disabled=+slider.value===0;
  el("next").disabled=slider.value===slider.max;
  for(const btn of el("jump").querySelectorAll("button"))
    btn.setAttribute("aria-pressed",+btn.value===t);
  el("unit").textContent=units[name];
  el("ticks").innerHTML=[0,.25,.5,.75,1].map(u=>"<span>"+fmt(limits[0]+u*(limits[1]-limits[0]))+"</span>").join("");
  heatmap(el("solver"),z,limits);
  heatmap(el("paper"),r,limits);
  profile(midline(z),midline(r),units[name]);
}
function choose(key){
  const old=run===runs.baseline?null:run?.frames[+slider.value].t;
  run=runs[key];
  for(const btn of el("cases").children) btn.setAttribute("aria-pressed",btn.value===key);
  const iso=key==="isothermal";
  field.options[2].disabled=iso;
  if(iso && field.value==="Te") field.value="ne";
  const n0=run.n0===null?"":` · n₀ = ${fmt(run.n0)} × 10¹⁵ m⁻³`;
  el("grid").innerHTML=`B<sub>z</sub> = ${fmt(run.B)} G · ${fmt(run.mm)} mm square${iso?" · Tₑ = 2 eV":""}<br>
    ${run.frames.length} frames · ${run.n}² grid${n0}`;
  slider.max=run.frames.length-1;
  const times=run.frames.map(f=>f.t);
  published=Object.keys(run.paper).map(Number);
  const target=key==="baseline"?10:(old??3);
  slider.value=times.indexOf(nearest(times,target));
  el("jump").innerHTML="<span>Paper times</span>";
  for(const t of published){
    const btn=document.createElement("button");
    btn.value=t;
    btn.textContent=t+" μs";
    btn.disabled=!times.includes(t);
    btn.onclick=()=>{slider.value=times.indexOf(t);draw()};
    el("jump").append(btn);
  }
  draw();
}
for(const btn of el("cases").children){
  btn.disabled=!runs[btn.value];
  btn.onclick=()=>choose(btn.value);
}
el("back").onclick=()=>{slider.stepDown();draw()};
el("next").onclick=()=>{slider.stepUp();draw()};
slider.oninput=field.onchange=el("clip").onchange=draw;
choose(runs.energy?"energy":Object.keys(runs)[0]);
</script>
</html>
"""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path("results"))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    path = args.out or args.root / "explorer.html"
    payload = json.dumps(collect(args.root), separators=(",", ":"), allow_nan=False)
    path.write_text(PAGE.replace("__DATA__", payload), encoding="utf8")
    print(f"Wrote {path} ({path.stat().st_size / 1e6:.1f} MB)")
