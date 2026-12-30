// Independently computed display statistics; no solver changes.
// The committed asset contains exact six-significant-figure source values from
// the reconstructed-tree runs only; no interpolation or simulated tissue measurements.
const COMBOS=[[],['gsh'],['vmat'],['iron'],['gsh','vmat'],['gsh','iron'],['vmat','iron'],['gsh','vmat','iron']];
const LABELS=['No added stress','GSH 50%','VMAT2 75%','Reactive iron 3×','GSH + VMAT2','GSH + iron','VMAT2 + iron','All three'];
const QUANT={b:['Total damage proxy','µM eq.'],g:['GSH','µM'],nad:['NADPH pool','normalized fraction'],atp:['ATP pool','normalized fraction'],mito:['Mitochondrial proxy','normalized fraction'],q:['Dopamine-o-quinone','µM']};
const REGION=['Soma','Dendrites','Axon','Boutons','Whole domain'];
const ROUTES=[['Quinone','var(--quin)'],['DOPAL','var(--dopal)'],['Oxidative','var(--oxi)']];
const COLORS={exp:'#f0bb6d',ref:'#3ccee2',contrast:'#f0bb6d'};
const finite=Number.isFinite;
export const ratio=(a,b)=>finite(a)&&finite(b)&&b!==0?a/b:null;
export function integral(samples,key){let a=0;for(let i=1;i<samples.length;i++){const x=samples[i-1],y=samples[i];if(![x[0],y[0],x[key],y[key]].every(finite)||y[0]<=x[0])throw new Error('Invalid time series');a+=(y[0]-x[0])*(x[key]+y[key])/2}return a;}
export function measures(samples,key){if(!samples.length||!samples.every(x=>finite(x[key])))throw new Error('Missing sample');let max=samples[0],min=max;for(const x of samples){if(x[key]>max[key])max=x;if(x[key]<min[key])min=x;}return {max:max[key],maxTime:max[0],min:min[key],minTime:min[0],end:samples.at(-1)[key],auc:integral(samples,key)}}
export function pick(d,{f,q,combo}){return d.runs.find(r=>r.f===f&&r.q===q&&r.combo.join()===combo.join());}
export function pair(d,{f,q,combo}){const exp=pick(d,{f,q,combo}),ref=pick(d,{f:1,q,combo});if(!exp||!ref)throw new Error('Selected matched pair not archived');if(exp.series.length!==ref.series.length||exp.series.some((x,i)=>x[0]!==ref.series[i][0]))throw new Error('Time grids differ');return {exp,ref}}
export function validate(bundle){if(bundle.schema!==1||bundle.datasets.length!==2)throw new Error('Unexpected data schema');for(const d of bundle.datasets){if(d.runs.length!==96||d.hours!==6)throw new Error('Unexpected sweep size or duration');let seen=new Set();for(const x of d.runs){const id=[x.f,x.q,x.combo.join()].join('|');if(seen.has(id))throw new Error('Duplicate run');seen.add(id);if(x.series.length!==21||x.series[0][0]!==0||x.series.at(-1)[0]!==6||x.end.length!==5||x.series.some((p,i)=>p.length!==7||p.some(v=>!finite(v))||(i&&p[0]<=x.series[i-1][0]))||x.end.some(p=>p.length!==11||p.some(v=>!finite(v))))throw new Error('Unexpected or nonfinite run data');pair(d,x);}}return true;}
const fmt=(v,d=4)=>!finite(v)?'—':v===0?'0':Math.abs(v)<.001||Math.abs(v)>=1e4?v.toExponential(Math.max(1,d-1)):Number(v.toPrecision(d)).toString();
const signed=(v)=>!finite(v)?'—':(v>0?'+':'')+fmt(v);
const ratioFmt=v=>finite(v)?'×'+(Math.abs(v-1)<.0001&&v!==1?v.toFixed(7):v.toFixed(4)):'not defined';
const $=id=>document.getElementById(id);
function cell(tr,t,numeric=false){const td=document.createElement('td');td.textContent=t;if(numeric)td.className='num';tr.append(td);return td}
function row(tbody,values){const tr=document.createElement('tr');values.forEach((v,i)=>cell(tr,v,i>0));tbody.append(tr);return tr}
function text(id,t){$(id).textContent=t}
function clear(el){el.replaceChildren()}
const nsp='http://www.w3.org/2000/svg';
function svgEl(parent,tag,attrs,content){const el=document.createElementNS(nsp,tag);for(const [k,v] of Object.entries(attrs))el.setAttribute(k,v);if(content!==undefined)el.textContent=content;parent.append(el);return el}
function csvEscape(v){const s=String(v??'');return /[",\n]/.test(s)?'"'+s.replaceAll('"','""')+'"':s}
function csv(rows){return rows.map(r=>r.map(csvEscape).join(',')).join('\n')+'\n'}
function save(name,body){const url=URL.createObjectURL(new Blob([body],{type:'text/csv;charset=utf-8'})),a=document.createElement('a');a.href=url;a.download=name;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000)}
let bundle;
const settings=()=>({dataset:+$('dataset').value,f:+$('fraction').value,q:+$('rate').value,comboIndex:+$('stress').value,combo:COMBOS[+$('stress').value],key:bundle.seriesKeys.indexOf($('quantity').value),quantity:$('quantity').value,mode:$('mode').value});
function qOptions(){const q=+$('rate').value;for(const o of $('fraction').options)o.disabled=q===0&&![.02,1].includes(+o.value);if($('fraction').selectedOptions[0]?.disabled)$('fraction').value='.02'}
function chart(exp,ref,s,idx){
 const svg=$('trace-chart');clear(svg);const W=920,H=350,l=78,r=18,t=16,b=45,ww=W-l-r,hh=H-t-b,ts=exp.series.map(a=>a[0]);const ev=exp.series.map(a=>a[s.key]),rv=ref.series.map(a=>a[s.key]);
 const streams=s.mode==='absolute'?[{v:rv,color:COLORS.ref,dash:'5 4'},{v:ev,color:COLORS.exp}]:[{v:ev.map((x,i)=>s.mode==='difference'?x-rv[i]:ratio(x,rv[i])),color:COLORS.contrast}];
 const visible=streams.flatMap(o=>o.v).filter(finite),center=s.mode==='ratio'?1:0;
 if(!visible.length){svgEl(svg,'text',{x:W/2,y:170,'text-anchor':'middle'},'No finite ratios in this pair');return;}
 let lo=Math.min(...visible),hi=Math.max(...visible);
 if(s.mode!=='absolute'||s.quantity==='b'){lo=Math.min(lo,center);hi=Math.max(hi,center)}
 if(hi===lo){const p=Math.max(1e-12,Math.abs(lo)*.02);lo-=p;hi+=p}
 else{const p=(hi-lo)*.08;lo-=p;hi+=p}
 const X=h=>l+ww*h/6,Y=v=>t+hh*(hi-v)/(hi-lo);
 for(let i=0;i<=5;i++){const v=lo+(hi-lo)*i/5,y=Y(v);svgEl(svg,'line',{x1:l,y1:y,x2:W-r,y2:y,class:'gridline'});svgEl(svg,'text',{x:l-8,y:y+4,'text-anchor':'end'},fmt(v,3))}
 for(let i=0;i<=6;i++){const x=X(i);svgEl(svg,'line',{x1:x,y1:t,x2:x,y2:H-b,class:'gridline'});svgEl(svg,'text',{x,y:H-b+21,'text-anchor':'middle'},i)}
 svgEl(svg,'line',{x1:l,y1:H-b,x2:W-r,y2:H-b,class:'axis'});svgEl(svg,'line',{x1:l,y1:t,x2:l,y2:H-b,class:'axis'});
 svgEl(svg,'text',{x:l+ww/2,y:H-9,'text-anchor':'middle'},'Simulated hours');svgEl(svg,'text',{x:12,y:18},s.mode==='ratio'?'ratio':QUANT[s.quantity][1]);
 if(s.mode!=='absolute')svgEl(svg,'line',{x1:l,y1:Y(center),x2:W-r,y2:Y(center),stroke:'#8aa2ad','stroke-dasharray':'6 5'});
 for(const o of streams){let d='',pen=false;for(let i=0;i<ts.length;i++){const v=o.v[i];if(!finite(v)){pen=false;continue;}d+=(pen?' L':'M')+X(ts[i]).toFixed(2)+' '+Y(v).toFixed(2);pen=true}
 svgEl(svg,'path',{d,stroke:o.color,fill:'none','stroke-width':2.5,'stroke-dasharray':o.dash||'none'});
 for(let i=0;i<ts.length;i++){if(!finite(o.v[i]))continue;const circ=svgEl(svg,'circle',{cx:X(ts[i]),cy:Y(o.v[i]),r:i===idx?5:2.7,fill:o.color,stroke:i===idx?'#fff':'none','stroke-width':1.5});svgEl(circ,'title',{},'h '+ts[i]+': '+fmt(o.v[i]));}}
 svgEl(svg,'line',{x1:X(ts[idx]),y1:t,x2:X(ts[idx]),y2:H-b,stroke:'#e9f5f6','stroke-width':1.2,'stroke-dasharray':'3 3'});
 svg.onclick=e=>{const m=svg.getScreenCTM();if(!m)return;const p=new DOMPoint(e.clientX,e.clientY).matrixTransform(m.inverse());const h=(p.x-l)*6/ww;let j=0;for(let k=1;k<ts.length;k++)if(Math.abs(ts[k]-h)<Math.abs(ts[j]-h))j=k;$('sample').value=j;renderTrace();};
 svg.setAttribute('aria-label',QUANT[s.quantity][0]+' '+s.mode+' over six hours at 21 stored samples; exact values in the table and exports.');
}
function renderTrace(){const s=settings(),{exp,ref}=pair(bundle.datasets[s.dataset],s),idx=Math.min(+$('sample').value,exp.series.length-1),e=exp.series[idx],r=ref.series[idx],unit=QUANT[s.quantity][1];
 text('trace-description',QUANT[s.quantity][0]+' · '+unit+' · volume-weighted mean of schematic terminal (bouton) sample only. Reference is f=1; all other settings matched.');
 chart(exp,ref,s,idx);text('sample-time',fmt(e[0])+' h');text('sample-exp',fmt(e[s.key]));text('sample-ref',fmt(r[s.key]));text('sample-diff',signed(e[s.key]-r[s.key]));text('sample-ratio',ratioFmt(ratio(e[s.key],r[s.key])));
}
function render(){if(!bundle)return;qOptions();const s=settings(),dataset=bundle.datasets[s.dataset],{exp,ref}=pair(dataset,s),unit=QUANT[s.quantity][1];
 text('pair-note',dataset.label+' · '+LABELS[s.comboIndex]+' · f='+s.f+' vs f=1 · q='+s.q+' · same time grid. '+(s.q===0?'Only f=.02 and f=1 exist when q=0; intermediate fractions were not run.':'No new solver run is performed.'));
 $('sample').max=exp.series.length-1;renderTrace();
 const m=measures(exp.series,s.key),n=measures(ref.series,s.key),body=$('metrics-table');clear(body);
 row(body,['Final ('+unit+')',fmt(m.end),fmt(n.end),signed(m.end-n.end)]);
 row(body,['Sample maximum ('+unit+')',fmt(m.max)+' at '+m.maxTime+' h',fmt(n.max)+' at '+n.maxTime+' h',signed(m.max-n.max)]);
 row(body,['Sample minimum ('+unit+')',fmt(m.min)+' at '+m.minTime+' h',fmt(n.min)+' at '+n.minTime+' h',signed(m.min-n.min)]);
 row(body,['Time integral ('+unit+'·h)',fmt(m.auc),fmt(n.auc),signed(m.auc-n.auc)]);
 const bars=$('bars'),rt=$('region-table');clear(bars);clear(rt);const bound=Math.max(...[...exp.end,...ref.end].map(v=>v[1]+v[2]+v[3]),1e-20);
 for(let i=0;i<REGION.length;i++){const a=exp.end[i],b=ref.end[i];for(const [v,label] of [[a,REGION[i]+' · selected'],[b,'f=1 reference']]){const outer=document.createElement('div');outer.className='bar-row'+(v===a?' group-label':'');const l=document.createElement('span');l.textContent=label;const track=document.createElement('div');track.className='bar-track';for(let j=0;j<3;j++){const x=document.createElement('span');x.style.width=100*v[j+1]/bound+'%';x.style.background=ROUTES[j][1];x.title=ROUTES[j][0]+': '+fmt(v[j+1])+' µM eq.';track.append(x)}const value=document.createElement('span');value.className='bar-value';value.textContent=fmt(v[0]);outer.append(l,track,value);bars.append(outer)}
 const lead=ROUTES[a.slice(1,4).indexOf(Math.max(...a.slice(1,4)))][0];row(rt,[REGION[i],fmt(a[0]),fmt(b[0]),signed(a[0]-b[0]),ratioFmt(ratio(a[0],b[0])),lead]);}
 const entries=COMBOS.map((combo,i)=>{const {exp:a,ref:b}=pair(dataset,{...s,combo});const ae=a.end[3][0],be=b.end[3][0];return {i,ae,be,delta:ae-be,auc:integral(a.series,1)-integral(b.series,1),ref:be,order:-i}});
 const rank=$('rank').value;entries.sort((a,b)=>b[rank]-a[rank]);const st=$('stress-table');clear(st);for(const x of entries){const tr=document.createElement('tr'),td=cell(tr,'');const btn=document.createElement('button');btn.textContent=LABELS[x.i];btn.onclick=()=>{$('stress').value=x.i;render();$('trace').scrollIntoView({block:'start'})};td.append(btn);[fmt(x.be),fmt(x.ae),signed(x.delta),signed(x.auc)].forEach(v=>cell(tr,v,true));if(x.i===s.comboIndex)tr.style.background='#244450';st.append(tr)}
 renderFactors();
 const ca=$('cal-table');clear(ca);for(const d of bundle.datasets){const {exp:a,ref:b}=pair(d,s);row(ca,[d.label,fmt(b.end[3][0]),fmt(a.end[3][0]),ratioFmt(ratio(a.end[3][0],b.end[3][0])),signed(integral(a.series,1)-integral(b.series,1))]);}
}
function traceExport(){const s=settings(),d=bundle.datasets[s.dataset],{exp,ref}=pair(d,s),headers=['source_blob','dataset','stress','f','q','time_h',...bundle.seriesKeys.slice(1).flatMap(k=>[k+'_exp',k+'_ref',k+'_difference',k+'_ratio'])],rows=exp.series.map((a,i)=>{const b=ref.series[i];return [d.blob,d.label,s.combo.join('+'),s.f,s.q,a[0],...a.slice(1).flatMap((v,j)=>[v,b[j+1],v-b[j+1],ratio(v,b[j+1])])]});save('paired-bouton-timecourse.csv',csv([headers,...rows]))}
function endpointExport(){const s=settings(),d=bundle.datasets[s.dataset],{exp,ref}=pair(d,s),head=['source_blob','dataset','stress','f','q','time_h','region',...bundle.endKeys.flatMap(k=>[k+'_exp',k+'_ref',k+'_difference',k+'_ratio'])],rows=exp.end.map((a,i)=>[d.blob,d.label,s.combo.join('+'),s.f,s.q,d.hours,bundle.regions[i],...a.flatMap((v,j)=>[v,ref.end[i][j],v-ref.end[i][j],ratio(v,ref.end[i][j])])]);save('paired-regional-endpoints.csv',csv([head,...rows]))}

export const FACTORS=[
 {id:'A',label:'GSH depletion',c:[-1,1,0,0,0,0,0,0]},
 {id:'B',label:'Low VMAT2',c:[-1,0,1,0,0,0,0,0]},
 {id:'C',label:'Reactive iron',c:[-1,0,0,1,0,0,0,0]},
 {id:'AB',label:'GSH × VMAT2',c:[1,-1,-1,0,1,0,0,0]},
 {id:'AC',label:'GSH × iron',c:[1,-1,0,-1,0,1,0,0]},
 {id:'BC',label:'VMAT2 × iron',c:[1,0,-1,-1,0,0,1,0]},
 {id:'ABC',label:'Three-way interaction',c:[-1,1,1,1,-1,-1,-1,1]},
 {id:'excess',label:'Beyond main effects',c:[2,-1,-1,-1,0,0,0,1]}
];
export function roundingHalfUnit(x){if(!Number.isFinite(x))throw new Error('Nonfinite corner');return x===0?0:0.5*10**(Math.floor(Math.log10(Math.abs(x)))-5)}
export function factorialContrasts(corners,uncertainty=Array(8).fill(0)){
 if(corners.length!==8||uncertainty.length!==8||corners.some(v=>!Number.isFinite(v))||uncertainty.some(v=>!Number.isFinite(v)||v<0))throw new Error('Need eight finite matched corners and nonnegative bounds');
 const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
 return FACTORS.map(f=>({id:f.id,label:f.label,value:dot(f.c,corners),rounding:dot(f.c.map(Math.abs),uncertainty)}));
}
export function factorialCube(dataset,{f,q,region,route,response}){
 if(!['exp','ref','delta'].includes(response)||!Number.isInteger(region)||region<0||region>=5||!Number.isInteger(route)||route<0||route>=4)throw new Error('Unknown factorial selection');
 const corners=[],uncertainty=[];
 for(const combo of COMBOS){const {exp,ref}=pair(dataset,{f,q,combo}),a=exp.end[region][route],b=ref.end[region][route];
  const [v,u]=response==='exp'?[a,roundingHalfUnit(a)]:response==='ref'?[b,roundingHalfUnit(b)]:[a-b,exp===ref?0:roundingHalfUnit(a)+roundingHalfUnit(b)];
  corners.push(v);uncertainty.push(u);
 }
 return {corners,uncertainty,contrasts:factorialContrasts(corners,uncertainty)};
}
const factorSettings=()=>({...settings(),region:+$('factor-region').value,route:+$('factor-route').value,response:$('factor-response').value});
const factorNames=['Selected f endpoint','Reference f=1 endpoint','Matched f difference'];
const factorResponses=['exp','ref','delta'];
const factorRoutes=['Total','Quinone','DOPAL','Oxidative'];
const roundingNote=x=>Math.abs(x.value)<=x.rounding?(x.rounding===0?'exact zero at stored precision':'sign unresolved by rounding'):'sign exceeds rounding bound';
function renderFactors(){
 if(!bundle)return;const s=factorSettings(),cubes=bundle.datasets.map(d=>factorialCube(d,s));
 text('factor-setting',REGION[s.region]+' · '+factorRoutes[s.route]+' · '+factorNames[factorResponses.indexOf(s.response)]+' · f='+s.f+' · q='+s.q+' · all units µM eq. · selected stress elsewhere does not change this full cube.');
 const target=$('factor-summary');clear(target);
 for(let i=0;i<cubes.length;i++){const x=cubes[i],label=bundle.datasets[i].label;for(const c of [x.contrasts[6],x.contrasts[7]]){const div=document.createElement('div');div.className='metric';const title=document.createElement('span');title.textContent=label+' · '+c.label;const val=document.createElement('b');val.textContent=signed(c.value);const note=document.createElement('span');note.textContent='Rounding bound ±'+fmt(c.rounding,2)+' · '+roundingNote(c);div.append(title,val,note);target.append(div)}}
 const bars=$('factor-bars');clear(bars);const limit=Math.max(1e-30,...cubes.flatMap(c=>c.contrasts.map(f=>Math.abs(f.value))));
 for(let i=0;i<cubes.length;i++){const g=document.createElement('div');g.className='factor-group';const h=document.createElement('h3');h.textContent=bundle.datasets[i].label;g.append(h);
  for(const c of cubes[i].contrasts){const line=document.createElement('div');line.className='factor-row';const l=document.createElement('span');l.textContent=c.label;
   const track=document.createElement('div');track.className='factor-track';const bar=document.createElement('i');const width=50*Math.abs(c.value)/limit;bar.style.left=(c.value<0?50-width:50)+'%';bar.style.width=width+'%';bar.style.background=c.value<0?'var(--ref)':'var(--mut)';if(Math.abs(c.value)<=c.rounding){bar.style.opacity='.45';l.className='factor-uncertain'}
   track.setAttribute('role','img');track.setAttribute('aria-label',c.label+': '+signed(c.value)+' µM eq., '+roundingNote(c));track.title=track.getAttribute('aria-label')+'; rounding bound ±'+fmt(c.rounding,3);track.append(bar);
   const v=document.createElement('span');v.className='factor-value';v.textContent=signed(c.value);v.title='Rounding bound ±'+fmt(c.rounding,3)+' · '+roundingNote(c);line.append(l,track,v);g.append(line)}
  bars.append(g)}
 const body=$('factor-corners');clear(body);for(let i=0;i<COMBOS.length;i++)row(body,[LABELS[i],fmt(cubes[0].corners[i],6),fmt(cubes[1].corners[i],6)]);
}
function factorExport(){
 const s=factorSettings(),headers=['source_blob','dataset','f','q','region','route','response','kind','id','value_uM_eq','rounding_bound_uM_eq'];
 const rows=bundle.datasets.flatMap(d=>{const c=factorialCube(d,s),base=[d.blob,d.label,s.f,s.q,bundle.regions[s.region],bundle.endKeys[s.route],s.response];return [...c.corners.map((v,i)=>[...base,'corner',LABELS[i],v,c.uncertainty[i]]),...c.contrasts.map(x=>[...base,'contrast',x.id,x.value,x.rounding])]});
 save('matched-stress-factorial.csv',csv([headers,...rows]));
}

async function boot(){try{const res=await fetch(new URL('./trajectory-atlas-data.json',import.meta.url));if(!res.ok)throw new Error('Archive unavailable ('+res.status+')');bundle=await res.json();validate(bundle);text('status',bundle.datasets.reduce((s,d)=>s+d.runs.length,0)+' tree runs · 21 stored samples per run · two rate sets · verified matching keys');$('results').hidden=false;['dataset','fraction','rate','stress','quantity','mode','rank'].forEach(id=>$(id).addEventListener('change',render));$('sample').addEventListener('input',renderTrace);$('trace-csv').addEventListener('click',traceExport);$('end-csv').addEventListener('click',endpointExport);['factor-region','factor-route','factor-response'].forEach(id=>$(id).addEventListener('change',renderFactors));$('factor-csv').addEventListener('click',factorExport);render()}catch(e){text('status','Unable to load archived data: '+e.message);$('results').hidden=true;console.error(e)}}
if(typeof document!=='undefined')boot();