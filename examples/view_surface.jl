# Surface viewer for a physical run written by gpu/earth.jl: a rotating globe
# and a flat map of elevation with the ocean, a time slider, and the history
# of temperature, ocean and land.
#
#     julia --project=examples examples/view_surface.jl simulations/earth64
#
# writes simulations/earth64/superficie.html (self-contained).

using PlanetGenesis
using TOML
using Printf

function surface_frames(dir)
    files = sort(filter(endswith(".pgs"), readdir(joinpath(dir, "surface"); join=true)))
    frames = []
    for f in files
        meta, arrays = PlanetGenesis.read_container(f)
        haskey(arrays, "elevation") || continue
        z = arrays["elevation"] .- meta["sea_level_m"]
        all(iszero, arrays["crust"]) && continue # magma ocean: no crust yet
        push!(frames, (; years=meta["years"], relief=z, crust=arrays["crust"]))
    end
    frames
end

function metrics(dir)
    lines = readlines(joinpath(dir, "metrics.csv"))
    head = split(lines[1], ',')
    rows = [parse.(Float64, split(l, ',')) for l in lines[2:end]]
    Dict(String(h) => [r[i] for r in rows] for (i, h) in enumerate(head))
end

json(x::AbstractFloat) = isfinite(x) ? @sprintf("%.4g", x) : "null"
json(x::Integer) = string(x)
json(x::AbstractString) = "\"" * x * "\""
json(v::AbstractVector) = "[" * join(json.(v), ",") * "]"

function write_viewer(dir)
    frames = surface_frames(dir)
    isempty(frames) && error("no surface with crust in $dir/surface")
    m = metrics(dir)
    nlat, nlon = size(frames[1].relief)
    data = join(
        [
            "{\"years\":" *
            json(f.years) *
            ",\"z\":[" *
            join((string(round(Int, x)) for x in vec(permutedims(f.relief))), ",") *
            "]}" for f in frames
        ],
        ",",
    )
    keys = [
        "years",
        "climate_T",
        "ocean_km",
        "land_fraction",
        "highest_km",
        "deepest_km",
        "plate_speed_cm_yr",
        "CO2_bar",
        "heat_flow_TW",
    ]
    history = "{" * join(["\"$k\":" * json(m[k]) for k in keys if haskey(m, k)], ",") * "}"
    html = replace(
        TEMPLATE,
        "%NLAT%" => string(nlat),
        "%NLON%" => string(nlon),
        "%FRAMES%" => "[" * data * "]",
        "%HISTORY%" => history,
    )
    path = joinpath(dir, "superficie.html")
    write(path, html)
    path
end

const TEMPLATE = raw"""<!DOCTYPE html>
<html lang="pt-BR"><head><meta charset="utf-8"><title>Superfície do planeta</title>
<style>
body{margin:0;font:14px system-ui,sans-serif;background:#0d1117;color:#e6edf3}
header{padding:12px 20px;border-bottom:1px solid #30363d}
h1{font-size:18px;margin:0 0 4px}
main{display:grid;grid-template-columns:420px 1fr;gap:16px;padding:16px 20px}
canvas{display:block;border-radius:6px}
#controls{display:flex;gap:12px;align-items:center;margin:8px 0}
input[type=range]{flex:1}
.stats{display:grid;grid-template-columns:repeat(4,1fr);gap:8px;margin-top:10px}
.stat{background:#161b22;border:1px solid #30363d;border-radius:6px;padding:8px}
.stat b{display:block;font-size:18px}
.legend{display:flex;align-items:center;gap:8px;font-size:12px;margin-top:6px}
#bar{height:10px;flex:1;border-radius:3px}
</style></head><body>
<header><h1>Superfície emergente</h1>
<div>Relevo isostático da crosta transportada pela convecção do manto; o oceano preenche as bacias.</div></header>
<main>
<div><canvas id="globe" width="400" height="400"></canvas>
<div class="legend">−6 km<div id="bar"></div>+8 km</div></div>
<div><canvas id="map" width="800" height="400" style="width:100%"></canvas>
<div id="controls"><button id="play">▶</button><input id="t" type="range" min="0" value="0"><span id="label"></span></div>
<div class="stats" id="stats"></div>
<canvas id="hist" width="800" height="180" style="width:100%;margin-top:10px"></canvas></div>
</main>
<script>
const NLAT=%NLAT%, NLON=%NLON%, F=%FRAMES%, H=%HISTORY%;
function color(z){
  if(z<0){const d=Math.min(-z/6000,1);return [20+30*(1-d),60+90*(1-d),120+100*(1-d)];}
  const s=[[0,[70,140,70]],[800,[140,170,90]],[2000,[170,140,90]],[3500,[130,100,80]],[5000,[230,230,230]]];
  for(let i=1;i<s.length;i++){if(z<=s[i][0]){const a=s[i-1],b=s[i],f=(z-a[0])/(b[0]-a[0]);
    return a[1].map((v,k)=>v+f*(b[1][k]-v));}}
  return [245,245,245];
}
const bar=document.getElementById('bar');
bar.style.background='linear-gradient(90deg,'+[-6000,-3000,-1,0,800,2000,3500,5000,8000].map(z=>'rgb('+color(z).map(Math.round)+')').join(',')+')';
const map=document.getElementById('map').getContext('2d');
const globe=document.getElementById('globe').getContext('2d');
let k=0, spin=0;
const slider=document.getElementById('t'); slider.max=F.length-1;
function fmt(y){return y>=1e9?(y/1e9).toFixed(2)+' bilhões de anos':y>=1e6?(y/1e6).toFixed(1)+' milhões de anos':Math.round(y/1e3)+' mil anos';}
function at(z,j,i){return z[((j%NLAT)+NLAT)%NLAT*NLON+((i%NLON)+NLON)%NLON];}
function drawMap(){
  const z=F[k].z, img=map.createImageData(800,400);
  for(let y=0;y<400;y++)for(let x=0;x<800;x++){
    const j=NLAT-1-Math.floor(y/400*NLAT), i=Math.floor(x/800*NLON);
    const c=color(at(z,j,i)), o=4*(y*800+x);
    img.data[o]=c[0];img.data[o+1]=c[1];img.data[o+2]=c[2];img.data[o+3]=255;}
  map.putImageData(img,0,0);
}
function drawGlobe(){
  const z=F[k].z, img=globe.createImageData(400,400), R=190;
  for(let y=0;y<400;y++)for(let x=0;x<400;x++){
    const u=(x-200)/R, v=(200-y)/R, r2=u*u+v*v, o=4*(y*400+x);
    if(r2>1){img.data[o+3]=0;continue;}
    const w=Math.sqrt(1-r2), tilt=0.35;
    const yy=v*Math.cos(tilt)+w*Math.sin(tilt), ww=-v*Math.sin(tilt)+w*Math.cos(tilt);
    const lat=Math.asin(yy), lon=Math.atan2(u,ww)+spin;
    const j=Math.floor((lat+Math.PI/2)/Math.PI*NLAT), i=Math.floor((((lon%(2*Math.PI))+2*Math.PI)%(2*Math.PI))/(2*Math.PI)*NLON);
    const c=color(at(z,Math.min(j,NLAT-1),i)), shade=0.35+0.65*Math.max(0,(u*-0.4+v*0.5+w*0.77));
    img.data[o]=c[0]*shade;img.data[o+1]=c[1]*shade;img.data[o+2]=c[2]*shade;img.data[o+3]=255;}
  globe.putImageData(img,0,0);
}
function nearest(y){let b=0;for(let i=0;i<H.years.length;i++)if(Math.abs(Math.log(H.years[i]+1)-Math.log(y+1))<Math.abs(Math.log(H.years[b]+1)-Math.log(y+1)))b=i;return b;}
function stats(){
  const i=nearest(F[k].years), s=document.getElementById('stats');
  const item=(t,v)=>'<div class="stat">'+t+'<b>'+v+'</b></div>';
  s.innerHTML=item('Temperatura',Math.round(H.climate_T[i])+' K')+item('Oceano',H.ocean_km[i].toFixed(2)+' km')+
    item('Terra emersa',(100*H.land_fraction[i]).toFixed(0)+'%')+item('Ponto mais alto',H.highest_km[i].toFixed(1)+' km')+
    item('Fossa mais funda',H.deepest_km[i].toFixed(1)+' km')+item('Placas',H.plate_speed_cm_yr[i].toFixed(1)+' cm/ano')+
    item('CO₂',H.CO2_bar[i].toPrecision(2)+' bar')+item('Fluxo de calor',Math.round(H.heat_flow_TW[i])+' TW');
  document.getElementById('label').textContent=fmt(F[k].years);
  drawHistory(F[k].years);
}
function drawHistory(now){
  const c=document.getElementById('hist').getContext('2d'), W=800, Hh=180;
  c.clearRect(0,0,W,Hh); c.fillStyle='#161b22'; c.fillRect(0,0,W,Hh);
  const t0=Math.log10(1e3), t1=Math.log10(H.years[H.years.length-1]);
  const X=y=>40+(Math.log10(Math.max(y,1e3))-t0)/(t1-t0)*(W-60);
  const series=[['climate_T',200,800,'#f0883e','T sup (K, 200–800)'],['ocean_km',0,4,'#58a6ff','oceano (km, 0–4)'],['land_fraction',0,1,'#7ee787','terra (0–1)']];
  series.forEach(([key,lo,hi,col,name],n)=>{c.strokeStyle=col;c.beginPath();let first=true;
    H.years.forEach((y,i)=>{if(y<1e3)return;const v=(H[key][i]-lo)/(hi-lo), py=Hh-20-Math.max(0,Math.min(1,v))*(Hh-40);
      first?c.moveTo(X(y),py):c.lineTo(X(y),py);first=false;});c.stroke();
    c.fillStyle=col;c.fillText(name,50+n*170,14);});
  c.strokeStyle='#e6edf3';c.beginPath();c.moveTo(X(now),20);c.lineTo(X(now),Hh-20);c.stroke();
  c.fillStyle='#8b949e';[1e3,1e6,1e9].forEach(y=>c.fillText(y>=1e9?'1 Ga':y>=1e6?'1 Ma':'1 ka',X(y)-10,Hh-5));
}
function show(){drawMap();drawGlobe();stats();}
slider.oninput=()=>{k=+slider.value;show();};
let playing=null;
document.getElementById('play').onclick=()=>{if(playing){clearInterval(playing);playing=null;return;}
  playing=setInterval(()=>{k=(k+1)%F.length;slider.value=k;show();},600);};
setInterval(()=>{spin+=0.02;drawGlobe();},80);
k=F.length-1;slider.value=k;show();
</script></body></html>
"""

if abspath(PROGRAM_FILE) == (@__FILE__)
    println(write_viewer(ARGS[1]))
end
