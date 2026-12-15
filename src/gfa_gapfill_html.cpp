#include "gfa_gapfill_html.hpp"
#include "gfa_gapfill.hpp"

#include "logger.hpp"
#include "save.hpp"

#include <iomanip>
#include <sstream>

// A JSON string literal with quotes and control characters escaped
std::string gapfill_html::json_string(const std::string& value) {
    std::string out;
    out.reserve(value.size() + 2);
    out.push_back('"');
    for (unsigned char c : value) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    constexpr char hex[] = "0123456789abcdef";
                    out += "\\u00";
                    out.push_back(hex[c >> 4]);
                    out.push_back(hex[c & 15]);
                } else {
                    out.push_back(static_cast<char>(c));
                }
        }
    }
    out.push_back('"');
    return out;
}

namespace {

// Page styles and layout; the script fills it from N (contigs) and E (joins)
constexpr const char* PAGE_HEAD = R"HTML(<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>kinasm gapfill report</title>
<style>
:root{--ink:#1b1f24;--ink2:#59636e;--ink3:#6e7781;--rule:#e3e6ea;--panel:#f6f7f9;--accent:#009e73}
*{box-sizing:border-box}
html,body{margin:0;height:100%}
body{display:flex;flex-direction:column;font:13px/1.45 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif;color:var(--ink);background:#fff}
button,input{font:inherit;color:inherit}
header{display:flex;align-items:flex-end;gap:32px;padding:16px 28px 14px;border-bottom:1px solid var(--rule)}
h1{margin:0;font-size:18px;font-weight:600;letter-spacing:-.01em}
h1 small{display:block;max-width:560px;margin-top:3px;font-size:12px;font-weight:400;color:var(--ink2)}
.kpis{display:flex;gap:28px;margin-left:auto}
.kpi b{display:block;font-size:20px;font-weight:600;font-variant-numeric:tabular-nums}
.kpi span,.label{font-size:10.5px;font-weight:600;letter-spacing:.07em;text-transform:uppercase;color:var(--ink3)}
main{flex:1;min-height:0;display:grid;grid-template-columns:272px 1fr}
aside{display:flex;flex-direction:column;min-height:0;border-right:1px solid var(--rule);background:var(--panel)}
.search{padding:14px 16px 10px}
.search input{width:100%;padding:7px 10px;border:1px solid var(--rule);border-radius:6px;background:#fff;outline:none}
.search input:focus{border-color:var(--ink3)}
.search .label{display:block;margin:12px 0 0}
#comps{flex:1;overflow:auto;padding:0 8px 12px}
.comp{display:grid;grid-template-columns:1fr auto;gap:2px 8px;width:100%;padding:8px 10px;border:0;border-left:3px solid transparent;border-radius:0 6px 6px 0;background:none;text-align:left;cursor:pointer}
.comp:hover{background:#eceef1}
.comp.on{border-left-color:var(--ink);background:#fff;box-shadow:0 0 0 1px var(--rule)}
.comp.none{color:var(--ink3)}
.comp .name{font-weight:600}
.comp .meta{font-size:11.5px;color:var(--ink2);font-variant-numeric:tabular-nums;text-align:right}
.comp .bar{grid-column:1/3;display:flex;height:3px;margin-top:3px;border-radius:2px;background:var(--rule);overflow:hidden}
.comp .bar i{background:var(--accent)}
.comp .bar s{background:#c3c9d0}
.comp .bar u{background:#cc79a7}
#view{min-width:0;overflow:auto;padding:18px 28px 28px}
.vhead{display:flex;align-items:baseline;gap:16px;flex-wrap:wrap}
h2{margin:0;font-size:16px;font-weight:600}
#facts{color:var(--ink2);font-variant-numeric:tabular-nums}
.tools{display:flex;align-items:center;gap:8px;margin-left:auto}
.tools label{display:flex;align-items:center;gap:5px;color:var(--ink2);cursor:pointer}
.btn{padding:4px 10px;border:1px solid var(--rule);border-radius:6px;background:#fff;cursor:pointer}
.btn:hover{border-color:var(--ink3)}
.legend{display:flex;flex-wrap:wrap;gap:16px;margin:10px 0 8px;color:var(--ink2);font-size:12px}
.legend span{display:flex;align-items:center;gap:6px}
.legend svg{overflow:visible}
#mini{display:block;width:100%;height:30px;margin-bottom:4px;cursor:pointer;user-select:none}
#plot{display:block;width:100%;cursor:grab;user-select:none}
#plot.drag{cursor:grabbing}
.hint{margin:4px 0 0;color:var(--ink3);font-size:11.5px}
.lower{display:grid;grid-template-columns:minmax(300px,360px) minmax(0,1fr);gap:24px;margin-top:22px}
#detail{position:sticky;top:0;align-self:start;padding:14px 16px;border:1px solid var(--rule);border-radius:8px;background:#fff}
.tablewrap{overflow-x:auto}
@media (max-width:1499px){.lower{grid-template-columns:minmax(0,1fr)}#detail{position:static}}
#detail .empty{color:var(--ink3)}
.chip{display:inline-block;padding:1px 8px;border-radius:10px;font-size:11.5px;font-weight:600}
.chip.kept{background:#dcf2ea;color:#00684c}
.chip.drop{background:#eceef1;color:var(--ink2)}
.chip.scaffold{background:#f6e3ee;color:#8a3b6b}
dl{display:grid;grid-template-columns:auto 1fr;gap:6px 14px;margin:12px 0 0}
dt{color:var(--ink2)}
dt[data-tip]{cursor:help;text-decoration:underline dotted var(--ink3);text-underline-offset:3px}
dd{margin:0;overflow-wrap:anywhere;font-variant-numeric:tabular-nums}
.phase{display:grid;grid-template-columns:minmax(36px,90px) auto;align-items:center;gap:0 8px;margin-bottom:4px;white-space:nowrap}
.phase .track{position:relative;height:6px;border-radius:3px;background:var(--rule)}
.phase .track i{position:absolute;left:0;top:0;bottom:0;border-radius:3px;background:var(--accent)}
.phase .track i.weak{background:#a3abb5}
.phase .track b{position:absolute;top:-2px;bottom:-2px;width:10px;margin-left:-5px;border:solid transparent;border-width:0 4px;background:var(--ink);background-clip:padding-box;cursor:help}
.tablebar{display:flex;align-items:center;gap:12px;margin-bottom:8px}
.seg{display:inline-flex;border:1px solid var(--rule);border-radius:6px;overflow:hidden}
.seg button{padding:3px 10px;border:0;background:#fff;cursor:pointer}
.seg button+button{border-left:1px solid var(--rule)}
.seg button.on{background:var(--ink);color:#fff}
#count{margin-left:auto;color:var(--ink3);font-variant-numeric:tabular-nums}
table{width:100%;border-collapse:collapse;font-size:12.5px;font-variant-numeric:tabular-nums}
th{position:sticky;top:0;padding:6px;border-bottom:1px solid var(--ink);background:#fff;font-weight:600;text-align:left;white-space:nowrap;cursor:pointer}
th.r,td.r{text-align:right}
th[data-dir="1"]::after{content:" \25B2";font-size:9px}
th[data-dir="-1"]::after{content:" \25BC";font-size:9px}
table.nosites .sites{display:none}
td{padding:5px 6px;border-bottom:1px solid var(--rule);white-space:nowrap}
tbody tr{cursor:pointer}
tbody tr:hover{background:var(--panel)}
tbody tr.on{background:#eaf6f1}
td .dot{display:inline-block;width:7px;height:7px;margin-right:6px;border-radius:50%;vertical-align:1px}
#tooltip{position:fixed;z-index:9;display:none;max-width:380px;padding:8px 10px;border-radius:6px;background:rgba(27,31,36,.94);color:#fff;font-size:12px;line-height:1.5;pointer-events:none}
#tooltip b{font-weight:600}
#tooltip .t2{color:#c6ccd3}
</style></head><body>
<header><h1>Gap filling report<small>Each join links two neighbouring contigs of one sample: filled through a bridge contig that spans the gap, or scaffolded with N's in the sample outputs (dotted line).</small></h1><div class="kpis" id="kpis"></div></header>
<main><aside><div class="search"><input id="query" type="search" placeholder="Find a contig or sample" autocomplete="off"><span class="label">Components</span></div><div id="comps"></div></aside>
<section id="view">
<div class="vhead"><h2 id="title"></h2><span id="facts"></span><div class="tools"><label><input type="checkbox" id="showDrop"> Show rejected joins</label><button class="btn" id="reset" type="button">Reset zoom</button><button class="btn" id="export" type="button">Download SVG</button></div></div>
<div class="legend" id="legend"></div>
<svg id="mini"></svg><svg id="plot"></svg>
<p class="hint">Drag across the overview to zoom in, drag the plot to pan, Ctrl + scroll to zoom, double-click to reset. Click a join for its evidence, then &uarr; &darr; to step through the table.</p>
<div class="lower"><div id="detail"></div><div><div class="tablebar"><span class="label">Joins</span><div class="seg" id="scope"><button data-v="comp" class="on" type="button">This component</button><button data-v="all" type="button">All components</button></div><div class="seg" id="status"><button data-v="all" class="on" type="button">All</button><button data-v="kept" type="button">Filled</button><button data-v="scaffold" type="button">Scaffolded</button><button data-v="drop" type="button">Rejected</button></div><span id="count"></span></div>
<div class="tablewrap"><table><thead><tr><th data-k="st">Status</th><th data-k="track">Haplotype</th><th data-k="c" class="r">Comp.</th><th data-k="l">Left &rarr; right contig</th><th data-k="b">Bridge</th><th data-k="g" class="r" data-tip="gap">Gap</th><th data-k="fill" class="r" data-tip="fill">Fill</th><th data-k="ps" class="r" data-tip="score">Phase score</th><th data-k="pp" class="r sites" data-tip="weaker">Phase sites</th></tr></thead><tbody id="rows"></tbody></table></div></div></div>
</section></main><div id="tooltip"></div>
<script>
)HTML";

// Draws the report: component list, track plot with zoom and pan, join detail and table
constexpr const char* PAGE_SCRIPT = R"HTML(// ------ Data ------
const COLOR={1:['#d4e5f2','#0072b2'],2:['#f7dbc8','#d55e00'],0:['#e6e8eb','#6e7781']};  // fill, line: hap1, hap2, co-assembly
const KEPT='#009e73',DROP='#a3abb5',SCAFFOLD='#cc79a7',INK='#1b1f24',NS='http://www.w3.org/2000/svg';
const LABEL=118,AXIS=24,LANE=20,GROUP=8,BAR=10,RIGHT=12;
const STATUS={kept:['Filled','Filled'],no_path:['No walk','No walk within the limits joins the two contigs'],low_phase:['Weak phase','At an end of the best bridge, the share of phase sites that agree with it is under --phase_prob'],
  used_end:['End used','A contig end was already joined'],coordinate_conflict:['Conflict','Clashes with a filled join on these contigs, or overlaps too much (--max_overlap)'],
  cycle:['Loop','Would close a loop'],haploid_conflict:['Two chromosomes','Would join contigs of two --haploid_ref chromosomes'],pending:['Not reached','Not reached by the selection'],scaffold:['Scaffolded',"N's join two neighbouring contigs that no fill joins"]};
const TIP={gap:'Gap between the two contigs; negative when they overlap',fill:'Bases filled into the gap',
  match:'Within --phase_win of each gap end: the small-bubble bases (all paths at most --phase_len bp) that the contig and the bridge both walk, as a share of the smaller of their two totals; NA without bubbles',
  score:"This bridge's phase match against the best bridge from the other haplotype of its sample: over 0.5, this one fits better; it ranks the bridges of a gap; 0.5 when even or nothing to compare",
  sites:"Up to --phase_sites small bubbles nearest each gap end where the contig and its other haplotype differ and the bridge's sample has both alleles: the share where the bridge has this contig's allele",
  weaker:'The share of phase sites agreeing with the bridge at the weaker end (phase_prob in out.gapfill.tsv); – where none were counted',
  tick:String(PHASE_PROB)};  // the --phase_prob tick
const $=id=>document.getElementById(id);
const isCoassembly=s=>/^coasm\d+$/.test(s);
const formatCount=n=>n.toLocaleString('en-US');
const formatLength=bp=>{const a=Math.abs(bp);return a>=1e6?(bp/1e6).toFixed(2)+' Mb':a>=1e4?(bp/1e3).toFixed(1)+' kb':formatCount(bp)+' bp'};
const formatGap=e=>e.g<0?formatLength(-e.g)+' overlap':formatLength(e.g);
const escapeHtml=s=>String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
const shortName=n=>n.n.startsWith(n.s+'.')?n.n.slice(n.s.length+1):n.n;
const isScaffold=e=>e.st==='scaffold',kind=e=>e.st==='kept'?'kept':isScaffold(e)?'scaffold':'drop';
const KIND_COLOR={kept:KEPT,scaffold:SCAFFOLD,drop:DROP};
const byId=new Map(N.map(n=>[n.i,n]));
const comps=new Map();
for(const n of N){
  if(!comps.has(n.c))comps.set(n.c,{id:n.c,bb:n.bb,contigs:[],joins:[]});
  comps.get(n.c).contigs.push(n);
}
E.forEach((e,i)=>{
  const l=byId.get(e.l),r=byId.get(e.r);
  e.i=i;e.track=l.s+' hap'+l.h+(r.h!==l.h?'→'+r.h:'');  // a --part_phase join not taken may cross to the other haplotype
  comps.get(e.c).joins.push(e);
});
for(const c of comps.values()){
  const lo=Math.min(0,...c.contigs.map(n=>n.x)),hi=Math.max(c.bb,...c.contigs.map(n=>n.x+n.b)),pad=(hi-lo)*.01;
  c.lo=lo-pad;c.hi=hi+pad;
  c.kept=c.joins.filter(e=>kind(e)==='kept').length;
  c.scaffolded=c.joins.filter(isScaffold).length;
  c.rejected=c.joins.filter(e=>kind(e)==='drop').length;
  c.tested=c.kept+c.rejected;
  c.samples=new Set(c.contigs.filter(n=>!isCoassembly(n.s)).map(n=>n.s)).size;
}
const order=[...comps.values()].sort((a,b)=>b.bb-a.bb||a.id-b.id);
const state={comp:null,lanes:null,sel:null,d0:0,d1:1,showDrop:false,scope:'comp',status:'all',sortKey:'st',sortDir:1,query:''};

// Add an SVG element with its attributes
function addSvg(tag,attrs,parent){
  const el=document.createElementNS(NS,tag);
  for(const k in attrs)el.setAttribute(k,attrs[k]);
  if(parent)parent.appendChild(el);
  return el;
}

// One lane per sample haplotype, more where its contigs overlap; co-assemblies share packed lanes at the bottom
function buildLanes(c){
  const groups=new Map(),rows=[],lane=new Map(),seps=[];
  for(const n of c.contigs){
    const key=isCoassembly(n.s)?'co-assembly':n.s+'\t'+n.h;
    if(!groups.has(key))groups.set(key,[]);
    groups.get(key).push(n);
  }
  let y=0,prev=null;
  for(const key of [...groups.keys()].sort((a,b)=>(a==='co-assembly')-(b==='co-assembly')||(a<b?-1:a>b?1:0))){
    const [sample,hap]=key.split('\t');
    if(prev!==null&&sample!==prev){seps.push(y+GROUP/2);y+=GROUP}
    const ends=[];
    for(const n of groups.get(key).sort((a,b)=>a.x-b.x)){
      let k=ends.findIndex(end=>end<=n.x);
      if(k<0){
        k=ends.length;ends.push(0);
        rows.push({y:y+k*LANE,sample:k===0&&sample!==prev?sample:'',hap:k===0&&hap?'hap'+hap:''});
      }
      ends[k]=n.x+n.b;
      lane.set(n.i,y+k*LANE);
    }
    y+=ends.length*LANE;prev=sample;
  }
  return {rows,lane,seps,height:y};
}

// Round axis ticks: 1, 2 or 5 times a power of ten, labelled in bp, kb or Mb
function makeTicks(d0,d1){
  const raw=(d1-d0)/7,p=Math.pow(10,Math.floor(Math.log10(raw))),step=[1,2,5,10].map(k=>k*p).find(s=>s>=raw);
  const unit=d1>=1e6?1e6:d1>=1e3?1e3:1,suffix=unit===1e6?' Mb':unit===1e3?' kb':' bp',digits=Math.max(0,-Math.floor(Math.log10(step/unit)+1e-9));
  const out=[];
  for(let k=Math.ceil(d0/step);k*step<=d1;++k)out.push({v:k*step,s:(k*step/unit).toFixed(digits)+suffix});
  return out;
}

// Contig bar with an arrow point at its end, on the left when it lies reversed
function outlineContig(x0,x1,y,reverse){
  const h=BAR/2,p=Math.min(5,(x1-x0)/2);
  return reverse?`M${x0},${y}L${x0+p},${y-h}H${x1}V${y+h}H${x0+p}Z`:`M${x0},${y-h}H${x1-p}L${x1},${y}L${x1-p},${y+h}H${x0}Z`;
}

// ------ Tooltip ------
const tip=$('tooltip');
function bindTooltip(el,html){  // the innermost element's tooltip wins
  el.onmousemove=ev=>{
    ev.stopPropagation();
    tip.innerHTML=html();tip.style.display='block';
    tip.style.left=Math.min(innerWidth-tip.offsetWidth-12,ev.clientX+14)+'px';
    tip.style.top=Math.min(innerHeight-tip.offsetHeight-12,ev.clientY+14)+'px';
  };
  el.onmouseleave=()=>{tip.style.display='none'};
}
// Hover help: data-tip names a TIP text, data-note holds a bar's own note
const bindTips=root=>root.querySelectorAll('[data-tip],[data-note]').forEach(el=>bindTooltip(el,()=>escapeHtml(el.dataset.note??TIP[el.dataset.tip])));
const describeContig=n=>`<b>${escapeHtml(n.n)}</b><br><span class="t2">${isCoassembly(n.s)?'co-assembly':escapeHtml(n.s)} hap${n.h} · ${formatLength(n.b)}${n.rv?' · reverse strand':''}</span><br>Layout ${formatLength(n.x)} – ${formatLength(n.x+n.b)}<br><span class="t2">${escapeHtml(n.a)} … ${escapeHtml(n.z)}</span>`;
const describeJoin=e=>`<b>${STATUS[e.st][0]}</b> · ${escapeHtml(e.track)}<br>${escapeHtml(byId.get(e.l).n)} → ${escapeHtml(byId.get(e.r).n)}<br>`+
  (isScaffold(e)?`Gap ${formatGap(e)} · ${formatCount(SCAFFOLD_N)} N's`:`<span class="t2">bridge ${escapeHtml(byId.get(e.b).n)}</span><br>Gap ${formatGap(e)} · filled ${e.wl?formatLength(e.wrc-e.wlc):'none'}`);

// ------ Track plot ------
// Contigs on their lanes along the layout, each join drawn from the left cut through the bridge to the right cut, a scaffold join as a dotted line
function drawPlot(){
  const c=state.comp,L=state.lanes,plot=$('plot'),W=plot.clientWidth||1000,pw=W-LABEL-RIGHT,H=AXIS+L.height+6;
  const X=bp=>LABEL+(bp-state.d0)/(state.d1-state.d0)*pw,Y=n=>AXIS+L.lane.get(n.i)+LANE/2;
  const sel=state.sel===null?null:E[state.sel],q=state.query.toLowerCase();
  const involved=sel?new Set([sel.l,sel.r,sel.b]):null,dim=n=>involved&&!involved.has(n.i)?.3:1;
  tip.style.display='none';
  plot.replaceChildren();
  plot.setAttribute('viewBox',`0 0 ${W} ${H}`);plot.setAttribute('height',H);
  addSvg('rect',{x:LABEL,y:0,width:pw,height:H},addSvg('clipPath',{id:'clip'},addSvg('defs',{},plot)));

  for(const t of makeTicks(state.d0,state.d1)){
    const x=X(t.v);
    addSvg('line',{x1:x,x2:x,y1:AXIS-5,y2:H,stroke:'#eef0f2'},plot);
    addSvg('text',{x,y:AXIS-9,'text-anchor':'middle','font-size':10,fill:'#6e7781'},plot).textContent=t.s;
  }
  for(const y of L.seps)addSvg('line',{x1:0,x2:W,y1:AXIS+y,y2:AXIS+y,stroke:'#e3e6ea'},plot);
  for(const r of L.rows){
    const y=AXIS+r.y+LANE/2+3.5;
    if(r.sample){
      const label=addSvg('text',{x:0,y,'font-size':11.5,'font-weight':600,fill:INK},plot);
      label.textContent=r.sample.length>11?r.sample.slice(0,10)+'…':r.sample;
      addSvg('title',{},label).textContent=r.sample;
    }
    if(r.hap)addSvg('text',{x:LABEL-10,y,'text-anchor':'end','font-size':10.5,fill:'#59636e'},plot).textContent=r.hap;
  }

  const g=addSvg('g',{'clip-path':'url(#clip)'},plot);
  for(const n of c.contigs){
    const x0=X(n.x),x1=Math.max(X(n.x+n.b),x0+1),y=Y(n);
    if(x1<LABEL||x0>W)continue;
    const [fill,line]=COLOR[isCoassembly(n.s)?0:n.h],hit=q&&n.n.toLowerCase().includes(q);
    const shape=addSvg('path',{d:outlineContig(x0,x1,y,n.rv),fill,stroke:hit?INK:line,'stroke-width':hit?1.6:.8,opacity:dim(n)},g);
    bindTooltip(shape,()=>describeContig(n));
    shape.onclick=ev=>{
      const e=c.joins.find(e=>(e.l===n.i||e.r===n.i||e.b===n.i)&&(kind(e)!=='drop'||state.showDrop));
      if(e&&!moved&&ev.detail===1)select(e);
    };
    const name=shortName(n),a=Math.max(x0,LABEL),b=Math.min(x1,W-RIGHT);
    if(b-a>name.length*6+12)addSvg('text',{x:(a+b)/2,y:y+3.5,'text-anchor':'middle','font-size':9.5,fill:'#3d454e','pointer-events':'none',opacity:dim(n)},g).textContent=name;
  }

  const joins=c.joins.filter(e=>kind(e)!=='drop'||state.showDrop||e===sel).sort((a,b)=>(a===sel)-(b===sel)||(a.st==='kept')-(b.st==='kept'));
  for(const e of joins){
    const l=byId.get(e.l),r=byId.get(e.r),b=byId.get(e.b),kept=e.st==='kept',color=e===sel?INK:KIND_COLOR[kind(e)],fade=sel&&e!==sel?.15:1;
    const p=[X(l.x+e.lp),Y(l)],z=[X(r.x+e.rp),Y(r)],b1=b?[X(b.x+e.bl),Y(b)]:p,b2=b?[X(b.x+e.br),Y(b)]:z,m1=(p[1]+b1[1])/2,m2=(b2[1]+z[1])/2,m=(p[1]+z[1])/2;
    if(Math.max(p[0],b1[0],b2[0],z[0])<LABEL||Math.min(p[0],b1[0],b2[0],z[0])>W)continue;
    const d=b?`M${p}C${p[0]},${m1} ${b1[0]},${m1} ${b1}L${b2}C${b2[0]},${m2} ${z[0]},${m2} ${z}`:`M${p}C${p[0]},${m} ${z[0]},${m} ${z}`;
    if(b){
      const dash=kept?'none':'4 3';
      addSvg('line',{x1:b1[0],y1:b1[1],x2:b2[0],y2:b2[1],stroke:color,'stroke-width':4,opacity:.45*fade},g);
      if(kept&&p[1]===z[1]&&z[0]>p[0])addSvg('line',{x1:p[0],y1:p[1],x2:z[0],y2:z[1],stroke:color,'stroke-width':3,'stroke-dasharray':dash,opacity:fade},g);
      addSvg('path',{d,fill:'none',stroke:color,'stroke-width':e===sel?2:1.3,'stroke-dasharray':dash,opacity:fade},g);
    }
    else addSvg('path',{d,fill:'none',stroke:color,'stroke-width':e===sel?2.6:2,'stroke-dasharray':'0.5 4','stroke-linecap':'round',opacity:fade},g);
    for(const [x,y] of [p,z])addSvg('circle',{cx:x,cy:y,r:2.6,fill:'#fff',stroke:color,'stroke-width':1.3,opacity:fade},g);
    const area=addSvg('path',{d,fill:'none',stroke:'#000','stroke-opacity':0,'stroke-width':10,style:'cursor:pointer'},g);
    bindTooltip(area,()=>describeJoin(e));
    area.onclick=ev=>{if(!moved&&ev.detail===1)select(e)};
  }
}

// Whole component with the shown window
function drawMini(){
  const c=state.comp,L=state.lanes,m=$('mini'),W=m.clientWidth||1000,pw=W-LABEL-RIGHT,scale=18/Math.max(L.height,LANE);
  const X=bp=>LABEL+(bp-c.lo)/(c.hi-c.lo)*pw;
  m.replaceChildren();m.setAttribute('viewBox',`0 0 ${W} 30`);
  addSvg('text',{x:0,y:18,'font-size':10.5,fill:'#6e7781'},m).textContent='Overview';
  addSvg('rect',{x:LABEL,y:3,width:pw,height:24,rx:3,fill:'#f6f7f9'},m);
  for(const n of c.contigs){
    const y=6+L.lane.get(n.i)*scale;
    addSvg('line',{x1:X(n.x),x2:Math.max(X(n.x+n.b),X(n.x)+1),y1:y,y2:y,stroke:COLOR[isCoassembly(n.s)?0:n.h][1],'stroke-width':1.2,opacity:.75},m);
  }
  for(const e of c.joins)if(kind(e)!=='drop'){const x=X(byId.get(e.l).x+e.lp);addSvg('line',{x1:x,x2:x,y1:24,y2:27,stroke:KIND_COLOR[kind(e)],'stroke-width':1.4},m)}
  addSvg('rect',{x:X(state.d0),y:2,width:Math.max(2,X(state.d1)-X(state.d0)),height:26,rx:2,fill:'rgba(27,31,36,.06)',stroke:INK,'stroke-width':1},m);
}

// ------ Detail and table ------
// A stretch of a contig on its original contig, and the strand it is laid on
function formatInterval(n,s){
  return (n.o!==n.n?escapeHtml(n.o)+':':'')+formatCount(s[0])+'–'+formatCount(s[1])+(n.rv?' (−)':' (+)');
}
// A share drawn as a bar with its value, the note on hover; where mark (--phase_prob) > 0, a tick at mark and the bar grey under it
function formatShare(v,value,note,mark){
  return `<div class="phase"${note?` data-note="${escapeHtml(note)}"`:''}><span class="track"><i${v<mark?' class="weak"':''} style="width:${v*100}%"></i>${mark>0?`<b data-tip="tick" style="left:${mark*100}%"></b>`:''}</span>${value}</div>`;
}
function formatPhase(side,v,target,bridge){
  return formatShare(Math.max(v,0),v<0?'NA':v.toFixed(2),`${side}: ${formatCount(target)} bp of bubbles on the contig, ${formatCount(bridge)} bp on the bridge`,0);
}
const share=(same,opposite)=>same+opposite?same/(same+opposite):0;  // of the phase sites at an end, those agreeing with the bridge; 0 without sites
const cutShare=(same,opposite)=>same+opposite?Math.floor(same*100/(same+opposite)):0;  // share in hundredths, cut as in the tsv column phase_prob
// The phase sites at an end
function formatSites(side,same,opposite,bp){
  const n=same+opposite;
  return formatShare(share(same,opposite),n?(cutShare(same,opposite)/100).toFixed(2):'none',
    `${side}: `+(n?`${formatCount(n)} sites within ${formatLength(bp)}, ${formatCount(same)} agree with the bridge`:'no phase sites, counts as 0'),PHASE_PROB);
}
// The tsv phase_prob of a join in hundredths, the weaker end; -1 where no phase site was counted
const cutPhaseProb=e=>e.pp===undefined||!e.pc.some(v=>v)?-1:Math.min(cutShare(e.pc[0],e.pc[1]),cutShare(e.pc[2],e.pc[3]));
// Why a join was rejected; a weak phase where both ends pass --phase_prob comes from --phase_guides
const rejectReason=e=>e.st==='low_phase'&&share(e.pc[0],e.pc[1])>=PHASE_PROB&&share(e.pc[2],e.pc[3])>=PHASE_PROB?
  'Both ends pass --phase_prob, but fewer than --phase_guides other samples have a bridge that passes it':STATUS[e.st][1];
// Evidence of the selected join
function drawDetail(){
  const e=state.sel===null?null:E[state.sel],box=$('detail');
  if(!e){box.innerHTML='<span class="label">Selected join</span><p class="empty">Click a join in the plot or a row of the table.</p>';return}
  const l=byId.get(e.l),r=byId.get(e.r),b=byId.get(e.b),kept=e.st==='kept',keep=kept?'kept':'would keep';
  if(isScaffold(e)){
    box.innerHTML=`<span class="label">Selected join</span><p><span class="chip scaffold">${STATUS.scaffold[0]}</span> ${escapeHtml(STATUS.scaffold[1])}</p><dl>
<dt>Haplotype</dt><dd>${escapeHtml(e.track)}, component ${e.c}</dd>
<dt>Left contig</dt><dd>${escapeHtml(l.n)}</dd>
<dt>Right contig</dt><dd>${escapeHtml(r.n)}</dd>
<dt>Gap</dt><dd>${formatGap(e)}</dd>
<dt>Joined by</dt><dd>${formatCount(SCAFFOLD_N)} N's</dd></dl>`;
    return;
  }
  box.innerHTML=`<span class="label">Selected join</span><p><span class="chip ${kept?'kept':'drop'}">${kept?STATUS[e.st][0]:'Rejected'}</span> ${kept?'':escapeHtml(rejectReason(e))}</p><dl>
<dt>Haplotype</dt><dd>${escapeHtml(e.track)}, component ${e.c}</dd>
<dt>Left contig</dt><dd>${escapeHtml(l.n)}<br><small>${keep} ${formatInterval(l,e.lk)}</small></dd>
<dt>Right contig</dt><dd>${escapeHtml(r.n)}<br><small>${keep} ${formatInterval(r,e.rk)}</small></dd>
<dt>Bridge</dt><dd>${escapeHtml(b.n)}<br><small>spans ${formatInterval(b,e.bs)}</small>${e.pb===undefined?'':`<br><small>phase match and score below are of ${escapeHtml(byId.get(e.pb).n)}, the bridge chosen for the gap</small>`}</dd>
<dt>Gap</dt><dd>${formatGap(e)}</dd>
<dt>${e.cp?'Copied from the bridge':'Fill'}</dt><dd>${e.wl?formatLength(e.wl)+', bases '+formatCount(e.wlc)+'–'+formatCount(e.wrc)+' filled in':'none'}</dd>
<dt>Other haplotype</dt><dd>${e.hs?'spans the gap too':'does not span the gap'}</dd>
<dt data-tip="match">Phase match</dt><dd>${formatPhase('Left',e.pl,e.plt,e.plb)}${formatPhase('Right',e.pr,e.prt,e.prb)}</dd>
<dt data-tip="score">Phase score</dt><dd>${formatShare(e.ps,e.ps.toFixed(2),'',0)}</dd>${e.pp===undefined?'':`
<dt data-tip="sites">Phase sites</dt><dd>${e.pp===1&&!e.pc.some(v=>v)?"not counted: one haplotype (--haploid_ref)":formatSites('Left',e.pc[0],e.pc[1],e.pw[0])+formatSites('Right',e.pc[2],e.pc[3],e.pw[1])}</dd>`}</dl>`;
  bindTips(box);
}
// Joins of this component or of all, filtered by status and search, in the chosen order
function drawTable(){
  const k=state.sortKey,q=state.query.toLowerCase(),key=e=>k==='l'?byId.get(e.l).n:k==='b'?(isScaffold(e)?'':byId.get(e.b).n):k==='st'?{kept:0,scaffold:1,drop:2}[kind(e)]+e.st:k==='fill'?(isScaffold(e)?SCAFFOLD_N:e.wrc-e.wlc):k==='ps'?(isScaffold(e)?-1:e.ps):k==='pp'?cutPhaseProb(e):e[k];
  const rows=(state.scope==='comp'?state.comp.joins:E).filter(e=>(state.status==='all'||kind(e)===state.status)&&
    (!q||[e.l,e.r,e.b].some(id=>byId.get(id)?.n.toLowerCase().includes(q)))).sort((a,b)=>{const x=key(a),y=key(b);return (x<y?-1:x>y?1:0)*state.sortDir||a.i-b.i});
  $('count').textContent=rows.length===1?'1 join':formatCount(rows.length)+' joins';
  document.querySelectorAll('th').forEach(th=>th.dataset.dir=th.dataset.k===k?state.sortDir:'');
  $('rows').innerHTML=rows.map(e=>`<tr data-i="${e.i}"${e.i===state.sel?' class="on"':''}><td><span class="dot" style="background:${KIND_COLOR[kind(e)]}"></span>${STATUS[e.st][0]}</td><td>${escapeHtml(e.track)}</td><td class="r">${e.c}</td><td>${escapeHtml(shortName(byId.get(e.l)))} → ${escapeHtml(shortName(byId.get(e.r)))}</td><td>${isScaffold(e)?'–':escapeHtml(byId.get(e.b).n)}</td><td class="r">${formatLength(e.g)}</td><td class="r">${isScaffold(e)?formatCount(SCAFFOLD_N)+" N's":e.wl?formatLength(e.wrc-e.wlc):'–'}</td><td class="r">${isScaffold(e)?'–':e.ps.toFixed(2)}</td><td class="r sites">${cutPhaseProb(e)<0?'–':(cutPhaseProb(e)/100).toFixed(2)}</td></tr>`).join('');
}
function markRows(){document.querySelectorAll('#rows tr').forEach(tr=>tr.classList.toggle('on',+tr.dataset.i===state.sel))}

// ------ Header and component list ------
function drawKpis(){
  const samples=new Set(N.filter(n=>!isCoassembly(n.s)).map(n=>n.s)).size,kept=E.filter(e=>kind(e)==='kept').length,scaffolded=E.filter(isScaffold).length;
  const kpi=[['Samples',samples],['Components',comps.size],['Contigs',N.length],['Joins tested',E.length-scaffolded],['Gaps filled',kept],['Rejected',E.length-scaffolded-kept],['Gaps scaffolded',scaffolded]];
  $('kpis').innerHTML=kpi.map(([name,v])=>`<div class="kpi"><b>${formatCount(v)}</b><span>${name}</span></div>`).join('');
  const swatch=(fill,line)=>`<svg width="22" height="10"><path d="${outlineContig(1,21,5,false)}" fill="${fill}" stroke="${line}" stroke-width=".8"/></svg>`;
  const link=(color,dash,width=1.5)=>`<svg width="22" height="10"><path d="M2,5H20" stroke="${color}" stroke-width="${width}" stroke-dasharray="${dash}" stroke-linecap="round"/></svg>`;
  $('legend').innerHTML=`<span>${swatch(...COLOR[1])}hap1 contig</span><span>${swatch(...COLOR[2])}hap2 contig</span><span>${swatch(...COLOR[0])}co-assembly</span>`+
    `<span>${link(KEPT,'none')}filled join, via the bridge</span><span>${link(SCAFFOLD,'0.5 4',2)}scaffolded join, with N's</span><span>${link(DROP,'4 3')}rejected join</span><span>arrow: contig direction</span>`;
}
const joinFacts=c=>[c.tested?`${c.kept} of ${c.tested} joins filled`:'',c.scaffolded?`${c.scaffolded} scaffolded`:''].filter(Boolean).join(' · ')||'no joins';
function drawList(){
  const q=state.query.toLowerCase();
  $('comps').replaceChildren(...order.filter(c=>!q||c.contigs.some(n=>n.n.toLowerCase().includes(q)||n.s.toLowerCase().includes(q))).map(c=>{
    const el=document.createElement('button'),total=Math.max(1,c.joins.length);
    el.type='button';el.className='comp'+(c===state.comp?' on':'')+(c.joins.length?'':' none');
    el.innerHTML=`<span class="name">Component ${c.id}</span><span class="meta">${formatLength(c.bb)}</span><span class="meta" style="text-align:left">${joinFacts(c)}</span><span class="meta">${c.contigs.length} contigs</span><span class="bar"><i style="width:${c.kept/total*100}%"></i><u style="width:${c.scaffolded/total*100}%"></u><s style="width:${c.rejected/total*100}%"></s></span>`;
    el.onclick=()=>{state.sel=null;showComp(c,c.lo,c.hi)};
    return el;
  }));
}
function drawAll(){
  const c=state.comp;
  $('title').textContent='Component '+c.id;
  $('facts').textContent=`${formatLength(c.bb)} component path · ${c.contigs.length} contigs · ${c.samples} samples · ${joinFacts(c)}`;
  drawList();drawPlot();drawMini();drawDetail();drawTable();
}

// ------ Interaction ------
let frame=0,drag=null,moved=false;
function redraw(){cancelAnimationFrame(frame);frame=requestAnimationFrame(()=>{drawPlot();drawMini()})}
// Clamp the window [a, b] to the component and keep at least 2 kb in view
function clampView(a,b){
  const c=state.comp,span=Math.min(c.hi-c.lo,Math.max(2000,b-a)),start=Math.max(c.lo,Math.min((a+b-span)/2,c.hi-span));
  state.d0=start;state.d1=start+span;
}
function setView(a,b){clampView(a,b);redraw()}
function showComp(c,a,b){
  state.comp=c;state.lanes=buildLanes(c);clampView(a,b);
  drawAll();
}
// Select a join, or clear it when selected again, and zoom to it
function select(e,fromTable){
  if(state.sel===e.i){state.sel=null;drawPlot();drawDetail();markRows();return}
  state.sel=e.i;
  const l=byId.get(e.l),r=byId.get(e.r),b=byId.get(e.b),at=b?[l.x+e.lp,r.x+e.rp,b.x+e.bl,b.x+e.br]:[l.x+e.lp,r.x+e.rp];
  const lo=Math.min(...at),hi=Math.max(...at),pad=Math.max(2e4,(hi-lo)*.4);
  if(state.comp.id!==e.c)showComp(comps.get(e.c),lo-pad,hi+pad);
  else{clampView(lo-pad,hi+pad);drawPlot();drawMini();drawDetail();markRows()}
  if(fromTable)$('plot').scrollIntoView({block:'nearest',behavior:'smooth'});
}
const plot=$('plot'),mini=$('mini');
plot.onpointerdown=ev=>{if(ev.button===0){drag={x:ev.clientX,d0:state.d0,d1:state.d1};moved=false}};
addEventListener('pointermove',ev=>{
  if(!drag)return;
  const dx=ev.clientX-drag.x;
  if(Math.abs(dx)>3){moved=true;plot.classList.add('drag')}
  if(moved){const bp=dx/(plot.clientWidth-LABEL-RIGHT)*(drag.d1-drag.d0);setView(drag.d0-bp,drag.d1-bp)}
});
for(const type of ['pointerup','pointercancel'])addEventListener(type,()=>{drag=null;plot.classList.remove('drag')});
plot.addEventListener('wheel',ev=>{
  if(!ev.ctrlKey&&!ev.metaKey)return;
  ev.preventDefault();
  const box=plot.getBoundingClientRect(),f=Math.exp(ev.deltaY*.002);
  const at=state.d0+Math.max(0,Math.min(1,(ev.clientX-box.left-LABEL)/(box.width-LABEL-RIGHT)))*(state.d1-state.d0);
  setView(at-(at-state.d0)*f,at+(state.d1-at)*f);
},{passive:false});
plot.ondblclick=()=>setView(state.comp.lo,state.comp.hi);
mini.onpointerdown=ev=>{
  const box=mini.getBoundingClientRect(),c=state.comp,pw=box.width-LABEL-RIGHT;
  const at=x=>c.lo+Math.max(0,Math.min(1,(x-box.left-LABEL)/pw))*(c.hi-c.lo),start=at(ev.clientX);
  const move=e=>{const end=at(e.clientX);if(Math.abs(e.clientX-ev.clientX)>3)setView(Math.min(start,end),Math.max(start,end))};
  const up=e=>{removeEventListener('pointermove',move);removeEventListener('pointerup',up);if(Math.abs(e.clientX-ev.clientX)<=3){const half=(state.d1-state.d0)/2;setView(start-half,start+half)}};
  addEventListener('pointermove',move);addEventListener('pointerup',up);
};
$('rows').onclick=ev=>{const tr=ev.target.closest('tr');if(tr)select(E[+tr.dataset.i],true)};
$('reset').onclick=()=>setView(state.comp.lo,state.comp.hi);
$('showDrop').onchange=ev=>{state.showDrop=ev.target.checked;drawPlot()};
$('query').oninput=ev=>{state.query=ev.target.value.trim();drawList();drawPlot();drawTable()};
for(const id of ['scope','status']){
  $(id).onclick=ev=>{
    const v=ev.target.dataset.v;if(!v)return;
    state[id]=v;
    $(id).querySelectorAll('button').forEach(b=>b.classList.toggle('on',b.dataset.v===v));
    drawTable();
  };
}
document.querySelectorAll('th').forEach(th=>th.onclick=()=>{
  state.sortDir=state.sortKey===th.dataset.k?-state.sortDir:1;state.sortKey=th.dataset.k;drawTable();
});
$('export').onclick=()=>{
  const copy=plot.cloneNode(true),a=document.createElement('a');
  copy.setAttribute('xmlns',NS);copy.setAttribute('font-family','Helvetica,Arial,sans-serif');
  a.href=URL.createObjectURL(new Blob([copy.outerHTML],{type:'image/svg+xml'}));
  a.download='component'+state.comp.id+'.svg';a.click();
  setTimeout(()=>URL.revokeObjectURL(a.href),1000);
};
// Escape clears the selection; Up and Down select the previous or next join of the table
addEventListener('keydown',ev=>{
  if(state.sel===null)return;
  if(ev.key==='Escape')select(E[state.sel]);
  if((ev.key==='ArrowUp'||ev.key==='ArrowDown')&&ev.target!==$('query')&&!ev.ctrlKey&&!ev.altKey&&!ev.metaKey&&!ev.shiftKey){
    const rows=[...$('rows').children],at=rows.findIndex(tr=>+tr.dataset.i===state.sel),down=ev.key==='ArrowDown';
    const next=rows[at<0?(down?0:rows.length-1):at+(down?1:-1)];  // a selection not in the table steps to its first or last row
    ev.preventDefault();
    if(next){select(E[+next.dataset.i]);$('rows').querySelector('tr.on').scrollIntoView({block:'nearest'})}
  }
});
addEventListener('resize',redraw);
if(E.every(e=>e.pp===undefined))document.querySelector('table').classList.add('nosites');  // no --part_phase sample
bindTips(document.querySelector('thead'));
drawKpis();
showComp(order[0],order[0].lo,order[0].hi);
</script></body></html>
)HTML";

}  // namespace

// The contigs and the joins tried between them, as the report shows them
void GfaGapfill::write_html_(const std::vector<Candidate>& candidates) const {
    if (params_.html_file.empty()) return;

    std::vector<gapfill_html::Contig> contigs;
    contigs.reserve(fragments_.size());
    for (uint32_t i = 0; i < fragments_.size(); ++i) {
        const Fragment& fragment = fragments_[i];
        if (!fragment.eligible) continue;
        const auto backbone = backbone_bp_.find(fragment.component);
        contigs.push_back({
            i, fragment.component, fragment.hap, fragment.length,
            backbone == backbone_bp_.end() ? 0 : backbone->second,
            fragment.layout_start, fragment.reverse,
            paths_[fragment.path_id].name, fragment.sample,
            vertex_name(fragment.vertices.front()),
            vertex_name(fragment.vertices.back()),
            original_contig(paths_[fragment.path_id])
        });
    }

    std::vector<gapfill_html::Connection> connections;
    connections.reserve(candidates.size());
    for (const Candidate& candidate : candidates) {
        gapfill_html::Connection connection;
        connection.component = fragments_[candidate.left].component;
        connection.left = candidate.left;
        connection.right = candidate.right;
        const uint32_t bridge = candidate.fill ? candidate.fill->taken_from : candidate.bridge;
        connection.bridge = bridge;
        connection.phase_bridge = candidate.bridge;
        connection.phase_left = candidate.left_boundary.phase.similarity;
        connection.phase_right = candidate.right_boundary.phase.similarity;
        connection.phase_left_target_bp = candidate.left_boundary.phase.target_bp;
        connection.phase_left_bridge_bp = candidate.left_boundary.phase.bridge_bp;
        connection.phase_right_target_bp = candidate.right_boundary.phase.target_bp;
        connection.phase_right_bridge_bp = candidate.right_boundary.phase.bridge_bp;
        connection.phase_score = candidate.phase_score;
        if (part_phase_.count(fragments_[candidate.left].sample)) {
            const GfaGapfillBoundary::PhaseSupport& left_phase = candidate.left_boundary.phase;
            const GfaGapfillBoundary::PhaseSupport& right_phase = candidate.right_boundary.phase;
            connection.phase_prob = candidate.phase_prob;
            connection.phase_sites = {left_phase.same_sites, left_phase.opposite_sites, right_phase.same_sites, right_phase.opposite_sites};
            connection.phase_sites_bp = {left_phase.sites_bp, right_phase.sites_bp};
        }
        connection.homolog_span = candidate.homolog_span;
        connection.gap_bp = candidate.target_overlaps ? -static_cast<int64_t>(candidate.target_distance) : static_cast<int64_t>(candidate.target_distance);

        connection.left_cut_bp = candidate.left_boundary.target_cut_bp;
        connection.right_cut_bp = candidate.right_boundary.target_cut_bp;
        connection.bridge_left_bp = candidate.left_boundary.bridge_cut_bp;
        connection.bridge_right_bp = candidate.right_boundary.bridge_cut_bp;
        if (bridge != candidate.bridge) {
            const Fragment& taken = fragments_[bridge];
            connection.bridge_left_bp = taken.path_bp[taken.index_of(candidate.fill->vertices.front()) + 1];
            connection.bridge_right_bp = taken.path_bp[taken.index_of(candidate.fill->vertices.back())];
        }
        const auto on_contig = [&](uint32_t fragment, uint64_t begin, uint64_t end) {
            const ContigRange range = fragments_[fragment].layout_to_contig_range(paths_[fragments_[fragment].path_id], begin, end);
            return std::array<uint64_t, 2>{range.begin, range.end};
        };
        connection.left_kept = on_contig(candidate.left, 0, connection.left_cut_bp);
        connection.right_kept = on_contig(candidate.right, connection.right_cut_bp, fragments_[candidate.right].length);
        connection.bridge_span = on_contig(bridge, connection.bridge_left_bp, connection.bridge_right_bp);
        if (candidate.fill) {
            connection.walk_length = candidate.fill->length;
            connection.copied = candidate.fill->copied || bridge != candidate.bridge;
            connection.walk_left_cut_bp = candidate.fill->left_cut;
            connection.walk_right_cut_bp = candidate.fill->right_cut;
        }

        switch (candidate.status) {
            case Candidate::KEPT: connection.status = "kept"; break;
            case Candidate::NO_PATH: connection.status = "no_path"; break;
            case Candidate::LOW_PHASE: connection.status = "low_phase"; break;
            case Candidate::USED_END: connection.status = "used_end"; break;
            case Candidate::COORDINATE_CONFLICT: connection.status = "coordinate_conflict"; break;
            case Candidate::CYCLE: connection.status = "cycle"; break;
            case Candidate::HAPLOID_CONFLICT: connection.status = "haploid_conflict"; break;
            default: connection.status = "pending"; break;
        }
        connections.push_back(std::move(connection));
    }

    // ------------------------------------------------ Scaffold joins: the N's the sample outputs put between neighbouring contigs ------------------------------------------------
    std::vector<gapfill_html::ScaffoldJoin> scaffold_joins;
    for (const auto& [sample, haps] : sample_chains_) {
        for (const std::vector<Chain>& hap : haps) {
            std::vector<const Chain*> chains;
            for (const Chain& chain : hap) chains.push_back(&chain);
            std::deque<Chain> scaffolds;
            join_scaffold_chains_(chains, scaffolds);
            for (const Chain& scaffold : scaffolds) {
                for (const Candidate& join : scaffold.gaps) {
                    if (join.fill) continue;
                    const Fragment& left = fragments_[join.left];
                    scaffold_joins.push_back({left.component, join.left, join.right, left.length, 0, fragments_[join.right].layout_start - left.layout_end()});
                }
            }
        }
    }
    gapfill_html::save(params_.html_file, contigs, connections, scaffold_joins, params_.scaffold_n, params_.phase_prob);
}

// Write the report: page head, the contigs (N), joins (E, the scaffold joins last), --scaffold_n (SCAFFOLD_N) and --phase_prob (PHASE_PROB) as script data, then the drawing script
void gapfill_html::save(
    const std::string& file,
    const std::vector<Contig>& contigs,
    const std::vector<Connection>& connections,
    const std::vector<ScaffoldJoin>& scaffold_joins,
    uint64_t scaffold_n,
    double phase_prob
) {
    stage_stream() << "Writing the gap-filling report to " << file << " ...\n";

    SAVE out(file);
    out.save(PAGE_HEAD);
    out.save("const N=[");
    for (size_t i = 0; i < contigs.size(); ++i) {
        const Contig& contig = contigs[i];
        if (i) out.save(",");
        std::ostringstream line;
        line << "{i:" << contig.id << ",c:" << contig.component
             << ",h:" << static_cast<uint32_t>(contig.hap)
             << ",b:" << contig.bp << ",bb:" << contig.backbone_bp
             << ",x:" << contig.start
             << ",rv:" << (contig.reverse ? 1 : 0)
             << ",n:" << json_string(contig.name)
             << ",s:" << json_string(contig.sample)
             << ",a:" << json_string(contig.first_vertex)
             << ",z:" << json_string(contig.last_vertex)
             << ",o:" << json_string(contig.contig) << "}";
        out.save(line.str());
    }
    out.save("];\nconst E=[");
    for (size_t i = 0; i < connections.size(); ++i) {
        const Connection& connection = connections[i];
        if (i) out.save(",");
        std::ostringstream line;
        line << std::fixed << std::setprecision(2)  // as the tsv writes them, so the page shows the tsv values
             << "{c:" << connection.component
             << ",l:" << connection.left << ",r:" << connection.right
             << ",b:" << connection.bridge
             << ",pl:" << connection.phase_left << ",pr:" << connection.phase_right
             << ",plt:" << connection.phase_left_target_bp
             << ",plb:" << connection.phase_left_bridge_bp
             << ",prt:" << connection.phase_right_target_bp
             << ",prb:" << connection.phase_right_bridge_bp
             << ",ps:" << connection.phase_score
             << ",hs:" << (connection.homolog_span ? 1 : 0)
             << ",lp:" << connection.left_cut_bp
             << ",rp:" << connection.right_cut_bp
             << ",bl:" << connection.bridge_left_bp
             << ",br:" << connection.bridge_right_bp
             << ",lk:[" << connection.left_kept[0] << ',' << connection.left_kept[1] << ']'
             << ",rk:[" << connection.right_kept[0] << ',' << connection.right_kept[1] << ']'
             << ",bs:[" << connection.bridge_span[0] << ',' << connection.bridge_span[1] << ']'
             << ",wl:" << connection.walk_length
             << ",wlc:" << connection.walk_left_cut_bp
             << ",wrc:" << connection.walk_right_cut_bp
             << ",g:" << connection.gap_bp;
        if (connection.copied) line << ",cp:1";
        if (connection.phase_bridge != connection.bridge) line << ",pb:" << connection.phase_bridge;
        if (connection.phase_prob >= 0.0) {
            const std::array<uint32_t, 4>& sites = connection.phase_sites;
            line << ",pp:" << connection.phase_prob << ",pc:[" << sites[0] << ',' << sites[1] << ',' << sites[2] << ',' << sites[3] << ']'
                 << ",pw:[" << connection.phase_sites_bp[0] << ',' << connection.phase_sites_bp[1] << ']';
        }
        line << ",st:" << json_string(connection.status) << "}";
        out.save(line.str());
    }
    for (size_t i = 0; i < scaffold_joins.size(); ++i) {
        const ScaffoldJoin& join = scaffold_joins[i];
        if (i || !connections.empty()) out.save(",");
        std::ostringstream line;
        line << "{c:" << join.component << ",l:" << join.left << ",r:" << join.right << ",lp:" << join.left_cut_bp << ",rp:" << join.right_cut_bp
             << ",g:" << join.gap_bp << ",st:\"scaffold\"}";
        out.save(line.str());
    }
    std::ostringstream threshold;
    threshold << "];\nconst SCAFFOLD_N=" << scaffold_n << ";\nconst PHASE_PROB=" << std::setprecision(17) << phase_prob << ";\n";
    out.save(threshold.str());
    out.save(PAGE_SCRIPT);
}
