import React,{useEffect,useMemo,useState} from 'react';
import {signaling,interactions,inputs,S} from './signaling.js';
import {Trace} from './panels.jsx';
const num=x=>!Number.isFinite(x)?'—':Math.abs(x)<1e-6?'0':Math.abs(x)>=100?x.toFixed(0):Math.abs(x)>=1?x.toFixed(2):Math.abs(x)>=.01?x.toFixed(3):x===0?'0':x.toExponential(1);
// Node positions on a 760 × 470 canvas: [x, y, group].
const pos={DA:[70,40,'in'],Glu:[380,40,'in'],'D1R':[70,110,'mem'],'D2R':[170,110,'mem'],A2AR:[270,110,'mem'],NMDAR:[380,110,'mem'],Cav1:[480,110,'mem'],mGluR5:[590,110,'mem'],CB1:[700,40,'in'],
 Golf:[100,180,'g'],'Gi/o':[210,180,'g'],Ca:[430,180,'ca'],Gq:[590,180,'g'],AC5:[60,250,'enz'],AC1:[190,250,'enz'],CaM:[430,250,'ca'],RGS4:[690,180,'enz'],'2-AG':[640,250,'ca'],
 PDE10A:[40,320,'enz'],cAMP:[130,320,'ca'],PKA:[230,320,'kin'],PP2B:[350,320,'ph'],CaMKII:[500,320,'kin'],Cdk5:[40,390,'kin'],PP2A:[130,390,'ph'],'DARPP-32':[250,390,'sc'],PP1:[390,390,'ph'],GluA1:[530,390,'sc'],AMPAR:[660,390,'sc']};
const kinds={act:['Activates','var(--accent)'],make:['Produces','var(--accent)'],bind:['Binds','var(--text-muted)'],phos:['Phosphorylates','var(--warning,#d9a441)'],dephos:['Dephosphorylates','var(--info,#7aa2f7)'],inh:['Inhibits','var(--danger,#e06c75)'],break:['Degrades','var(--danger,#e06c75)']};
function Network({level,type,pick,setPick}){
 const hidden=type==='d1'?['D2R','A2AR','Gi/o','mGluR5','Gq','RGS4','2-AG','CB1']:['D1R'];
 const edges=interactions.map((e,i)=>({e,i})).filter(({e})=>!hidden.includes(e[0])&&!hidden.includes(e[1]));
 return <svg className="cycle network" viewBox="0 0 760 430" role="img" aria-label="Protein interaction network of the medium spiny neuron spine">
  <defs>{Object.entries(kinds).map(([k,[,c]])=><marker key={k} id={'m-'+k} viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto">{k==='inh'||k==='break'?<rect x="7" y="0" width="2.5" height="10" fill={c}/>:<path d="M0,0 L10,5 L0,10 z" fill={c}/>}</marker>)}</defs>
  {edges.map(({e,i})=>{const a=pos[e[0]],b=pos[e[1]],on0=pick===i;
   if(e[0]===e[1])return <path key={i} d={`M${a[0]+12},${a[1]-13} C${a[0]+50},${a[1]-48} ${a[0]+78},${a[1]-8} ${a[0]+36},${a[1]-3}`} fill="none" stroke={kinds[e[2]][1]} strokeWidth={on0?3:1.2} strokeOpacity={pick===null||on0?.9:.25} markerEnd={`url(#m-${e[2]})`} onMouseEnter={()=>setPick(i)} onClick={()=>setPick(i)} style={{cursor:'pointer'}}><title>{e[0]} → {e[1]}: {e[3]}</title></path>;
   const dx=b[0]-a[0],dy=b[1]-a[1],L=Math.hypot(dx,dy),ux=dx/L,uy=dy/L,on=pick===i;
   return <line key={i} x1={a[0]+ux*24} y1={a[1]+uy*13} x2={b[0]-ux*30} y2={b[1]-uy*15} stroke={kinds[e[2]][1]} strokeWidth={on?3:1.2} strokeOpacity={pick===null||on?.9:.25} markerEnd={`url(#m-${e[2]})`} onMouseEnter={()=>setPick(i)} onClick={()=>setPick(i)} style={{cursor:'pointer'}}><title>{e[0]} → {e[1]}: {e[3]}</title></line>;})}
  {Object.entries(pos).filter(([k])=>!hidden.includes(k)).map(([k,[x,y]])=>{const v=Math.max(0,Math.min(1,level[k]??0));
   return <g key={k}><rect x={x-34} y={y-13} width="68" height="26" rx="5" fill="var(--accent)" fillOpacity={.08+.6*v} stroke="var(--border)"/><text x={x} y={y+4} textAnchor="middle" className="cycle-title">{k}</text></g>;})}
 </svg>;
}
export function SignalingTab({run}){
 const [type,setType]=useState('d1'),[input,setInput]=useState('pair'),[delay,setDelay]=useState(.6),[pick,setPick]=useState(null),[win,setWin]=useState(null);
 const p=run.params,args={type,input,delay,train:run.electro.train,rest:run.electro.rest,p,v:run.series[0].v,e0:run.series[0].e};
 useEffect(()=>{setWin(null);setPick(null);},[run,type]);
 const r=useMemo(()=>signaling(args),[run,type,input,delay]);
 const mx=k=>r.rows.reduce((m,x)=>Math.max(m,x[k]),0),mn=k=>r.rows.reduce((m,x)=>Math.min(m,x[k]),1);
 const level={DA:r.peak.e/.5,Glu:input==='pair'||input==='pre'?1:0,D1R:mx('d1')*3,D2R:mx('d2'),A2AR:1,NMDAR:input==='pair'?1:input==='pre'?.3:0,Cav1:input==='pair'||input==='post'?1:0,mGluR5:input==='pair'||input==='pre'?1:0,
  Golf:type==='d1'?Math.min(1,S.gainD1*mx('d1')):1,'Gi/o':mx('d2'),Ca:r.peak.ca/2,CaM:mx('cam'),AC1:mx('ac1'),AC5:type==='d1'?Math.min(1,S.gainD1*mx('d1')):1-mn('d2'),cAMP:r.peak.camp/1.5,PDE10A:1,PKA:r.peak.pka/.05,PP2B:mx('pp2b'),CaMKII:mx('ckp'),
  Cdk5:.5,PP2A:.3+mx('pka')*5,'DARPP-32':r.peak.p34/5,PP1:mn('pp1'),GluA1:mx('s831')*mx('s845')*2,AMPAR:(r.post-.5)/1.5,Gq:r.peak.ecb,RGS4:r.peak.pka/.05,'2-AG':r.peak.ecb,CB1:(1-r.pre)*2};
 const shown=interactions.filter(e=>type==='d1'?!['D2R','A2AR','Gi/o','mGluR5','Gq','RGS4','2-AG','CB1'].some(h=>e[0]===h||e[1]===h):e[0]!=='D1R'&&e[1]!=='D1R');
 const window=()=>setWin([-1,-.6,-.2,0,.2,.6,1,1.4].map(d=>({t:d,w:100*(signaling({...args,input:'pair',delay:d,record:1}).weight-1)})));
 return <>
 <section className="panel"><div className="panel-heading"><div><h2>Spine signaling: dopamine and calcium to CaMKII, LTP and LTD</h2><p>Reduced model of one corticostriatal spine · dopamine from the firing pattern selected on the left · {r.rows.at(-1).t.toFixed(0)} s</p></div></div>
  <div className="msn-controls inset sig-controls"><label>Neuron type <select aria-label="Medium spiny neuron type" value={type} onChange={e=>setType(e.target.value)}><option value="d1">D1 MSN (direct pathway)</option><option value="d2">D2 MSN (indirect pathway)</option></select></label>
   <label>Cortical input <select aria-label="Cortical input pattern" value={input} onChange={e=>setInput(e.target.value)}>{Object.entries(inputs).map(([k,l])=><option key={k} value={k}>{l}</option>)}</select></label>
   <label className="control"><span><span>Pairing leads dopamine burst by</span><output>{delay.toFixed(1)} s</output></span><input type="range" aria-label="Delay from pairing to dopamine burst" min="-1" max="1.4" step=".1" value={delay} disabled={input!=='pair'} onChange={e=>setDelay(+e.target.value)}/></label></div>
  <dl className="readout inset"><div><dt>Outcome after {r.rows.at(-1).t.toFixed(0)} s</dt><dd>{r.outcome}</dd></div><div><dt>Synaptic weight</dt><dd>{(100*r.weight).toFixed(0)}% <small>postsynaptic {(100*r.post).toFixed(0)}% × presynaptic {(100*r.pre).toFixed(0)}%</small></dd></div><div><dt>Peak CaMKII activity</dt><dd>{(100*r.peak.act).toFixed(0)}% <small>Thr286-P {(100*mx('ckp')).toFixed(0)}%</small></dd></div><div><dt>Peak cAMP / PKA</dt><dd>{num(r.peak.camp)} µM <small>{num(1000*r.peak.pka)} nM catalytic</small></dd></div><div><dt>Lowest free PP1</dt><dd>{(100*mn('pp1')).toFixed(0)}% <small>pThr34 peak {num(r.peak.p34)} µM</small></dd></div></dl>
  <p className="caption inset trace-label">Synaptic weight: total (solid) and postsynaptic AMPA receptors (dashed)</p>
  <Trace rows={r.rows} keys={[['w','var(--accent)'],['post','var(--text-muted)','4 4']]} unit="× baseline" label="Synaptic weight: total (solid) and postsynaptic AMPA receptors (dashed)" height={130} minSpan={.2}/>
  <p className="caption inset trace-label">CaMKII: active (solid) and Thr286-phosphorylated (dashed)</p>
  <Trace rows={r.rows} keys={[['ck','var(--accent)'],['ckp','var(--text-muted)','4 4']]} unit="fraction" label="CaMKII: active (solid) and Thr286-phosphorylated (dashed)" height={120} floor={0} minSpan={.2}/>
  <p className="caption inset trace-label">cAMP (solid) and spine calcium (dashed)</p>
  <Trace rows={r.rows} keys={[['camp','var(--accent)'],['ca','var(--text-muted)','4 4']]} unit="µM" label="cAMP (solid) and spine calcium (dashed)" height={120} floor={0}/>
  <p className="caption inset trace-label">Free PP1 (solid) and GluA1 Ser845 phosphorylation (dashed)</p>
  <Trace rows={r.rows} keys={[['pp1','var(--accent)'],['s845','var(--text-muted)','4 4']]} unit="fraction" label="Free PP1 (solid) and GluA1 Ser845 phosphorylation (dashed)" height={120} floor={0} minSpan={.2}/>
  <p className="caption inset trace-label">Extracellular dopamine reaching the spine</p>
  <Trace rows={r.rows} keys={[['da','var(--accent)']]} unit="µM" label="Extracellular dopamine reaching the spine" height={100} floor={0}/>
  <p className="caption inset">{input==='pair'?`Pairing trains start ${Math.abs(delay).toFixed(1)} s ${delay<0?'after':'before'} 10, 20, … s and each raises spine Ca²⁺ to about ${S.caPair} µM`:input==='none'?'No cortical input in this run, so spine Ca²⁺ stays at rest':'Single cortical events arrive once a second from 10 s and raise spine Ca²⁺ only slightly'}; dopamine bursts start on even seconds when the firing pattern is “Bursts every 2 s”. The chosen firing pattern runs for the challenge duration and pacemaker firing runs before and after it. In a D1 MSN, Ca²⁺/calmodulin primes AC1 and a dopamine burst arriving shortly afterwards makes cAMP; PKA phosphorylates DARPP-32 at Thr34, which shuts off PP1 and lets CaMKII stay phosphorylated, so GluA1 is inserted (LTP). Without the burst, PP1 and calcineurin win and the synapse depresses (LTD). In a D2 MSN the sign is reversed: tonic dopamine holds AC1 off through Gi/o and permits endocannabinoid LTD, and a pause in dopamine releases the A2A-driven cAMP signal. LTP and LTD here are model weights, not measured EPSC or spine-volume changes.</p></section>
 <section className="panel"><div className="panel-heading"><div><h2>Protein interactions in the spine</h2><p>{shown.length} interactions in the {type==='d1'?'D1':'D2'} MSN model · fill shows peak activity in this run · hover or select an arrow</p></div><div className="net-legend">{Object.entries(kinds).filter(([k])=>k!=='make'&&k!=='break').map(([k,[l,c]])=><span key={k} style={{'--c':c}}>{k==='act'?'Activates or produces':k==='inh'?'Inhibits or degrades':l}</span>)}</div></div>
  <Network level={level} type={type} pick={pick} setPick={setPick}/>
  <p className="caption inset">{pick!==null?<><strong>{interactions[pick][0]} → {interactions[pick][1]}</strong> · {kinds[interactions[pick][2]][0].toLowerCase()} · {interactions[pick][3]} · {interactions[pick][4]}</>:'Select an arrow to see the site, constant and source.'}</p>
  <div className="table-scroll inset"><table><thead><tr><th>From</th><th>To</th><th>Type</th><th>Site, constant or role</th><th>Source</th></tr></thead><tbody>{shown.map((e,i)=><tr key={i}><td>{e[0]}</td><td>{e[1]}</td><td>{kinds[e[2]][0]}</td><td>{e[3]}</td><td>{e[4]}</td></tr>)}</tbody></table></div></section>
 <section className="panel"><div className="panel-heading"><div><h2>Timing window for dopamine</h2><p>Weight change after pairing trains, as a function of how long pairing leads the dopamine burst · uses the current firing pattern</p></div><div className="toggle"><button onClick={window}>Compute window</button></div></div>
  {win?<><p className="caption inset trace-label">Synaptic weight change against pairing-to-dopamine delay (x axis in seconds)</p>
  <Trace rows={win} keys={[['w','var(--accent)']]} unit="% change" label="Synaptic weight change against pairing-to-dopamine delay (x axis in seconds)" height={150} minSpan={10}/><div className="table-scroll inset"><table><thead><tr><th>Pairing leads burst by</th>{win.map(x=><th key={x.t}>{x.t} s</th>)}</tr></thead><tbody><tr><td>Weight change</td>{win.map(x=><td key={x.t}>{x.w.toFixed(0)}%</td>)}</tr></tbody></table></div></>:<p className="caption inset">Eight runs of the spine model, about a second. Bursts repeat every 2 s, so pairing that starts 1 s after one burst also starts 1 s before the next.</p>}
  <p className="caption inset">Yagishita et al. (2014) found that dopamine enlarges D1 MSN spines only when it arrives 0.3 to 2 s after glutamatergic input. Published constants used here: AC1 latency {S.kAC} s⁻¹, PKA EC₅₀ {S.ecPKA} µM, DARPP-32 {S.d32} µM, PP1 {S.pp1} µM, CaMKII {S.ck} µM, Thr34 kinase/phosphatase {S.kT34}/{S.kT34dp} s⁻¹, Thr286 dephosphorylation {S.kT286dp} s⁻¹ (Urakubo et al. 2020). Receptor gain, cAMP synthesis and breakdown, the calmodulin Hill function, AMPA receptor trafficking rates, the LTP threshold and the endocannabinoid branch are our assumptions, set so the model reproduces the reported signs of plasticity; they are not fitted to data.</p></section>
 </>;
}
