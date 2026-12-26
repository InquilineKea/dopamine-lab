import React,{useMemo,useState} from 'react';
import {K,quantal} from './model.js';
import {simulateMSN,msnModel,daModel} from './electro.js';
import morph from './morphologies.js';
const num=(x)=>!Number.isFinite(x)?'—':x===0?'0':Math.abs(x)<.001?x.toExponential(2):x.toLocaleString('en-US',{maximumFractionDigits:3});
const SITE=602.2/K.rho; // molecules per µM in the tissue share of one release site
const pct=x=>{const r=(100*x).toFixed(0);return `${r==='-100'&&x>-1?(100*x).toFixed(1):r}%`;};
export function Trace({rows,keys,height=150,unit,label,floor,minSpan=0,xfmt=v=>v.toFixed(1)+' s'}){
 const W=760,H=height,L=52,B=22,T=10,xs=rows.map(r=>r.t),x0=xs[0],x1=xs[xs.length-1];let lo=Infinity,hi=-Infinity;
 for(const r of rows)for(const [k] of keys){const v=r[k];if(v<lo)lo=v;if(v>hi)hi=v;}
 if(floor!==undefined)lo=Math.min(lo,floor);if(hi-lo<minSpan){const mid=(hi+lo)/2;lo=mid-minSpan/2;hi=mid+minSpan/2;if(floor!==undefined&&lo<floor){hi+=floor-lo;lo=floor;}}if(hi-lo<1e-12)hi=lo+1;
 const X=t=>L+(t-x0)/(x1-x0)*(W-L-8),Y=v=>T+(1-(v-lo)/(hi-lo))*(H-T-B);
 return <svg className="trace" viewBox={`0 0 ${W} ${H}`} role="img" aria-label={label}>
  <line x1={L} y1={H-B} x2={W-8} y2={H-B} stroke="var(--border)"/><line x1={L} y1={T} x2={L} y2={H-B} stroke="var(--border)"/>
  {keys.map(([k,color,dash])=><polyline key={k} fill="none" stroke={color} strokeWidth="1.3" strokeDasharray={dash} points={rows.map(r=>`${X(r.t).toFixed(1)},${Y(r[k]).toFixed(1)}`).join(' ')}/>)}
  <text x={L-6} y={T+8} textAnchor="end">{num(hi)}</text><text x={L-6} y={H-B} textAnchor="end">{num(lo)}</text><text x={8} y={H/2} transform={`rotate(-90 8 ${H/2})`} textAnchor="middle">{unit}</text>
  {[0,.25,.5,.75,1].map(f=><text key={f} x={X(x0+f*(x1-x0))} y={H-6} textAnchor={f===1?"end":"middle"}>{xfmt(x0+f*(x1-x0))}</text>)}
 </svg>;
}
function Cycle({c,label}){
 const box=(x,y,w,t,s)=><g><rect x={x} y={y} width={w} height="44" rx="5" fill="var(--surface-raised)" stroke="var(--border)"/><text x={x+w/2} y={y+19} textAnchor="middle" className="cycle-title">{t}</text><text x={x+w/2} y={y+34} textAnchor="middle">{s}</text></g>;
 const arrow=(x1,y1,x2,y2,k,name,tx,ty,anchor='middle')=><g><line x1={x1} y1={y1} x2={x2} y2={y2} stroke="var(--accent)" strokeWidth={Math.max(1,Math.min(7,2+Math.log10(Math.max(c[k],1e-6)/.01)*1.4))} markerEnd="url(#arrowhead)"/><text x={tx} y={ty} textAnchor={anchor} className="cycle-title">{name}</text><text x={tx} y={ty+13} textAnchor={anchor}>{num(c[k])} µM/s · {num(c[k]*SITE)} /s</text></g>;
 return <svg className="cycle" viewBox="0 0 760 330" role="img" aria-label={`Dopamine cycle fluxes, ${label}`}>
  <defs><marker id="arrowhead" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="5" markerHeight="5" orient="auto-start-reverse"><path d="M0 0L10 5L0 10z" fill="var(--accent)"/></marker></defs>
  {box(20,143,120,'Tyrosine → L-DOPA','TH / AADC')}{box(300,143,150,'Cytosolic dopamine','terminal')}{box(300,20,150,'Vesicular store','VMAT2-loaded')}{box(590,20,150,'Extracellular','striatal pool')}{box(300,266,150,'DOPAL + H₂O₂','MAO route')}{box(590,266,150,'Dopamine-o-quinone','oxidation route')}{box(590,143,150,'Lost from pool','non-DAT clearance')}
  {arrow(140,165,296,165,'synthesis','Synthesis',218,150)}
  {arrow(345,143,345,68,'vmat','VMAT2 uptake',338,98,'end')}{arrow(405,64,405,139,'leak','Vesicle leak',412,98,'start')}
  {arrow(450,42,586,42,'release','Spike-evoked release',518,14)}
  {arrow(630,64,454,150,'dat','DAT reuptake',560,118,'start')}
  {arrow(665,64,665,139,'ecsLoss','',0,-40)}<text x="672" y="98" className="cycle-title">Loss</text><text x="672" y="111">{num(c.ecsLoss)} µM/s</text>
  {arrow(375,187,375,262,'mao','MAO',368,222,'end')}{arrow(450,180,600,262,'oxidation','Autoxidation',535,212,'start')}
 </svg>;
}
function peak(r,region,dat){let best=0,tb=0;for(let t=1e-5;t<5;t*=1.03){const c=quantal(r,t,region,dat);if(c>best){best=c;tb=t;}}return [best,tb];}
function MSN({name,setName,drive,setDrive,d1,d2}){
 const cell=morph.msn.find(n=>n.name===name)||morph.msn[1],run=useMemo(()=>simulateMSN({duration:1000,drive}),[drive]);
 const lines=useMemo(()=>{const s=cell.swc,N=s.length/6;let x0=1e9,x1=-1e9,y0=1e9,y1=-1e9;for(let i=0;i<N;i++){x0=Math.min(x0,s[6*i+1]);x1=Math.max(x1,s[6*i+1]);y0=Math.min(y0,s[6*i+2]);y1=Math.max(y1,s[6*i+2]);}
  const k=Math.min(300/(x1-x0),300/(y1-y0)),X=x=>10+(x-x0)*k+(300-(x1-x0)*k)/2,Y=y=>10+(y-y0)*k+(300-(y1-y0)*k)/2,out=[];
  for(let i=0;i<N;i++){const p=s[6*i+5];if(p>=0&&s[6*i]!==1)out.push([X(s[6*p+1]),Y(s[6*p+2]),X(s[6*i+1]),Y(s[6*i+2]),Math.max(.8,s[6*i+4]/10*2*k)]);}
  return {out,soma:[X(0),Y(0),Math.max(4,cell.somaR*k)],k};},[cell]);
 const shade=`var(--map-${Math.min(8,Math.floor(d2*8.999))})`;
 return <div className="msn"><div><svg viewBox="0 0 320 320" role="img" aria-label={`Medium spiny neuron ${cell.name}, shaded by D2 receptor occupancy`}>{lines.out.map((l,i)=><line key={i} x1={l[0]} y1={l[1]} x2={l[2]} y2={l[3]} stroke={shade} strokeWidth={l[4]} strokeLinecap="round"/>)}<circle cx={lines.soma[0]} cy={lines.soma[1]} r={lines.soma[2]} fill={shade}/><line x1="12" y1="308" x2={12+50*lines.k} y2="308" stroke="var(--text-muted)"/><text x="12" y="302">50 µm</text></svg>
  <p className="caption">{cell.name} · {cell.species}, {cell.region} · {cell.cellType} · {cell.dendLen.toLocaleString()} µm dendrite · {cell.method}. Shade: D2 occupancy at the mean striatal dopamine level.</p></div>
  <div><div className="msn-controls"><label>Reconstruction <select aria-label="Medium spiny neuron reconstruction" value={cell.name} onChange={e=>setName(e.target.value)}>{morph.msn.map(n=><option key={n.name}>{n.name}</option>)}</select></label><label className="control"><span><span>Synaptic drive</span><output>{drive.toFixed(2)} µA/cm²</output></span><input type="range" aria-label="MSN synaptic drive" min="0" max="4" step=".05" value={drive} onChange={e=>setDrive(+e.target.value)}/></label></div>
  <Trace rows={run.trace.filter((_,i)=>i%2===0)} keys={[['v','var(--accent)']]} unit="mV" label="Medium spiny neuron membrane potential" height={170} minSpan={20}/>
  <dl className="readout"><div><dt>MSN firing rate</dt><dd>{num(run.rate)} Hz</dd></div><div><dt>D1 occupancy (EC₅₀ 1 µM)</dt><dd>{num(100*d1)}%</dd></div><div><dt>D2 occupancy (EC₅₀ 10 nM)</dt><dd>{num(100*d2)}%</dd></div></dl>
  <p className="caption">McCarthy et al. (2011) membrane: g<sub>Na</sub> {msnModel.gna}, g<sub>K</sub> {msnModel.gk}, g<sub>M</sub> {msnModel.gm}, g<sub>L</sub> {msnModel.gl} mS/cm². Receptor occupancy is a readout only: dopamine does not change this MSN's conductances here, and the MSN does not take part in the damage chemistry.</p></div></div>;
}
export function FiringTab({run,base,p}){
 const [msn,setMsn]=useState('Apr12IR3a'),[drive,setDrive]=useState(1.6),[shown,setShown]=useState('run');
 const multi=p.membrane==='multi',e=run.electro,b=base.electro,c=shown==='run'?run.flux.cycle:base.flux.cycle;
 const ecs=e.ecs.map((r,i)=>({...r,ref:b.ecs[i]?.e}));
 const mean=run.series.filter(r=>r.t<=run.params.duration&&r.t>0).reduce((a,r,_,all)=>a+r.e/all.length,0)||run.final.e;
 const rows=[['synthesis','Synthesis (TH/AADC)'],['vmat','Cytosol → vesicles (VMAT2)'],['leak','Vesicles → cytosol (leak)'],['release','Vesicles → extracellular (spikes)'],['dat','Extracellular → cytosol (DAT)'],['ecsLoss','Extracellular loss (non-DAT)'],['mao','Cytosol → DOPAL + H₂O₂ (MAO)'],['oxidation','Cytosol → quinone (autoxidation)']];
 return <>
 <section className="panel"><div className="panel-heading"><div><h2>Action potentials of the dopamine neuron</h2><p>{multi?'150 compartments on the Meza et al. (2018) reconstruction, effective channels from sampledopamineneuron':'Kuznetsova et al. (2010) conductances, one compartment'} · first 4 s of the challenge</p></div>{multi?<p className="caption" style={{margin:0}}><span style={{color:'var(--accent)'}}>━ Soma</span> · <span style={{color:'var(--text-muted)'}}>┅ Distal axon</span> · <span style={{color:'var(--chart-3,#d9a441)'}}>━ Distal dendrite (888 µm)</span></p>:<div className="line-legend"><span>Experiment</span><span>Reference</span></div>}</div>
  <Trace rows={e.voltage} keys={multi?[['vd','var(--chart-3,#d9a441)'],['va','var(--text-muted)','4 4'],['v','var(--accent)']]:[['v','var(--accent)']]} unit="mV" label="Dopamine neuron membrane potential" minSpan={20}/>
  <Trace rows={ecs} keys={[['e','var(--accent)'],['ref','var(--text-muted)','4 4']]} unit="µM" label="Striatal extracellular dopamine, 1 ms steps plotted every 5 ms" floor={0} height={130}/>
  <dl className="readout inset"><div><dt>Steady firing rate</dt><dd>{num(run.firing.rate)} Hz <small>reference {num(run.firing.tonic)} Hz</small></dd></div><div><dt>Spikes in the 4 s shown</dt><dd>{e.spikes.length}</dd></div><div><dt>Peak extracellular dopamine</dt><dd>{num(1000*e.ecs.reduce((m,r)=>Math.max(m,r.e),0))} nM</dd></div><div><dt>{multi?'ATP to extrude Na⁺ entry':'Na⁺/K⁺ pump ATP use'}</dt><dd>{num(run.firing.atp)} µM/s <small>{multi?'whole-cell volume, 1 ATP per 3 Na⁺':'somatic volume'}</small></dd></div>{multi&&<div><dt>Soma to distal axon</dt><dd>{e.lag===null?'no spike':num(e.lag)+' ms'}</dd></div>}</dl>
  <p className="caption inset">Top: {multi?'membrane potential at the soma, the distal axon compartment (dashed) and the most distal dendrite. The channels are effective families from sampledopamineneuron, not the fitted kinetics of Meza et al.; the model has D2-autoreceptor feedback and no depolarization block. Release is triggered by the distal-axon spike.':'membrane potential (L-type Ca²⁺, SK, A-type and delayed-rectifier K⁺, fast Na⁺, Na⁺/K⁺ pump, Na⁺ and Ca²⁺ balance).'} Bottom: well-mixed striatal extracellular dopamine with the vesicular store held at its value before the challenge (so later depletion of the store or of the releasable pool appears in the flux table and the map, not in this trace), integrated in 1 ms steps and plotted every 5 ms, solid for the experiment and dashed for the reference; each spike adds P<sub>r</sub>·N₀·ρ/α = {num(1000*K.fRel*K.vref/K.alphaStr)} nM at the reference store, cleared by DAT (V<sub>max</sub> {K.vmaxStr} µM/s, K<sub>m</sub> {K.kmStr} µM). Injected current {p.firing==='silent'?-.2:p.drive} µA/cm² {multi?`is applied at the soma as ${num((p.firing==='silent'?-.2:p.drive)*171)} pA (density × 171 pF whole-cell capacitance).`:'is a density on this compartment, not a whole-cell pA value.'}</p></section>
 <section className="panel"><div className="panel-heading"><div><h2>Dopamine flux through each step of the cycle</h2><p>Mean over the challenge in terminal boutons · µM/s and molecules/s per release site</p></div><div className="toggle"><button className={shown==='run'?'on':''} onClick={()=>setShown('run')}>Experiment</button><button className={shown==='base'?'on':''} onClick={()=>setShown('base')}>Reference</button></div></div>
  <Cycle c={c} label={shown}/>
  <div className="table-scroll inset"><table><thead><tr><th>Step</th><th>Experiment µM/s</th><th>Reference µM/s</th><th>Experiment molecules/s</th><th>Change</th></tr></thead><tbody>{rows.map(([k,l])=><tr key={k}><td>{l}</td><td>{num(run.flux.cycle[k])}</td><td>{num(base.flux.cycle[k])}</td><td>{num(run.flux.cycle[k]*SITE)}</td><td>{base.flux.cycle[k]>0?pct(run.flux.cycle[k]/base.flux.cycle[k]-1):'—'}</td></tr>)}</tbody></table></div>
  <p className="caption inset">Terminal concentrations follow Best et al. (2009): amount per tissue share of one release site, 1/ρ = {(1/K.rho).toFixed(1)} µm³, so 1 µM = {num(SITE)} molecules. Synthesis ({num(27.3)} µM/h) and MAO (10 /h) are Best's steady-state values; release and reuptake use Dreyer et al. (2010) and Rice &amp; Cragg (2008). Vesicle leak and VMAT2 uptake nearly cancel, so their difference, not either number, is the net loading.</p></section>
 <section className="panel"><div className="panel-heading"><div><h2>How far does one released quantum spread?</h2><p>Rice &amp; Cragg (2008) point-source solution · D = {K.Dfree} µm²/s at 37 °C · Q = {K.q.toLocaleString()} molecules</p></div></div>
  <div className="table-scroll inset"><table><thead><tr><th>Distance</th><th>Striatum peak</th><th>Time to peak</th><th>Striatum peak, no DAT</th><th>SNc peak</th></tr></thead><tbody>{[.5,1,2,5,10].map(r=>{const a=peak(r,'str',p.dat),n=peak(r,'str',0),s=peak(r,'snc',p.dat);return <tr key={r}><td>{r} µm</td><td>{num(a[0])} µM</td><td>{num(1000*a[1])} ms</td><td>{num(n[0])} µM</td><td>{num(s[0])} µM</td></tr>;})}</tbody></table></div>
  <p className="caption inset">C(r,t) = Q / [α(4πD*t)<sup>3/2</sup>] · exp(−r²/4D*t) · exp(−k′t), with D* = D/λ². Striatum: α {K.alphaStr}, λ {K.lambdaStr}, D* {num(K.Dfree/K.lambdaStr**2)} µm²/s, k′ = {num(K.vmaxStr/K.kmStr)} s⁻¹ × DAT. SNc: α {K.alphaSnc}, λ {K.lambdaSnc}, D* {num(K.Dfree/K.lambdaSnc**2)} µm²/s, k′ = {K.kSnc} s⁻¹ × DAT. Within about 1 µm uptake barely changes the peak: diffusion and dilution set it.</p></section>
 <section className="panel"><div className="panel-heading"><div><h2>Postsynaptic medium spiny neuron</h2><p>Reconstructed striatal MSN from your neuron-explorer repository · receptor occupancy from the extracellular pool</p></div></div>
  <MSN name={msn} setName={setMsn} drive={drive} setDrive={setDrive} d1={mean/(mean+K.d1)} d2={mean/(mean+K.d2)}/></section>
 <p className="caption">Dopamine neuron compartment: g<sub>Na</sub> {daModel.gna*1e6}, g<sub>KDR</sub> {daModel.gkdr*1e6}, g<sub>A</sub> {daModel.ga*1e6}, g<sub>CaL</sub> {daModel.gcal*1e6}, g<sub>SK</sub> {daModel.gsk*1e6} µS/cm²; diameter {daModel.diam} µm; 35 °C.</p>
 </>;
}
