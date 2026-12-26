import React,{useState} from 'react';
import {LineChart,Line,Legend,XAxis,YAxis,CartesianGrid,Tooltip,ResponsiveContainer,ReferenceLine} from 'recharts';
import base from './p187s.json';
import calibrated from './p187s-cal.json';
const sets={default:base,calibrated};
import {manifold} from './p187s.js';
const colors=['#8fa3ad','#35c2b0','#e0a43a','#e36a5c','#7c8cf0','#b678d8','#d98a4a','#f04f7a'];
const regions=[['all','Whole neuron'],['soma','Soma'],['dendrite','Dendrites'],['axon','Axon'],['bouton','Boutons']].filter(([k])=>k==='all'||base.runs.some(r=>!r.slow&&r.final[k]));
const keys=[['b','Total protein damage proxy'],['bq','Quinone protein adducts'],['bl','DOPAL protein adducts'],['bh','Oxidative protein damage'],['gsx','GSH lost as exported conjugates'],['q','Dopamine-o-quinone']];
const fmt=x=>Number.isFinite(x)?x.toFixed(x>=10?1:2):'—';
const edge=b=>b.f?`f ≈ ${b.f.toFixed(2)}`:`none (at most ×${fmt(b.max)})`;
// Selections persist while the tab is unmounted.
const saved={q:1,region:'all',key:'b',rates:'default'};
const pickRun=(runs,q,f)=>runs.find(r=>r.combo.length===3&&r.q===q&&r.f===f);
const save=(name,body)=>{const a=document.createElement('a'),u=URL.createObjectURL(new Blob([body],{type:'application/json'}));a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),1000);};
export function P187STab(){
 const [q,setQ0]=useState(saved.q),[region,setRegion0]=useState(saved.region),[key,setKey0]=useState(saved.key),[rates,setRates0]=useState(saved.rates),data=sets[rates],cal=rates==='calibrated',wt0=data.runs.find(r=>!r.slow&&!r.combo.length&&r.q===1&&r.f===1).final.all;
 const setQ=v=>{saved.q=v;setQ0(v);},setRegion=v=>{saved.region=v;setRegion0(v);},setKey=v=>{saved.key=v;setKey0(v);},setRates=v=>{saved.rates=v;setRates0(v);};
 const hasSlow=data.runs.some(r=>r.slow),rows=manifold(data,{q,region,key}),slow=hasSlow&&['b'].includes(key)?manifold(data,{q,key,slow:true}):null;
 const chart=data.fractions.map((f,k)=>Object.fromEntries([['f',f],...rows.map((r,j)=>['c'+j,r.points[k].ratio])]));
 const tree=data.runs.filter(r=>!r.slow),worst=pickRun(tree,1,data.fractions[0]),wt=pickRun(tree,1,1),early=Math.max(1,worst.series.findIndex(m=>m.hour>=1)),last=Math.min(worst.series.length,wt.series.length)-1,at=k=>worst.series[k].b/wt.series[k].b;
 const drift=`×${at(early).toFixed(2)} at ${worst.series[early].hour.toFixed(1)} h and ×${at(last).toFixed(2)} at ${worst.series[last].hour.toFixed(1)} h for mean bouton damage with all stressors, f = ${data.fractions[0]}, rate 1×`;
 const swing=k=>(Math.ceil(1e4*Math.max(...tree.flatMap(r=>r.series.map(m=>Math.abs(1-m[k]/r.series[0][k])))))/100).toFixed(2);
 return <>
 <section className="panel"><div className="panel-heading"><div><h2>NQO1 P187S: working-enzyme fraction × stressors</h2><p>Precomputed on the reconstructed-tree reaction–diffusion model · {data.neuron} · {data.nodes} volumes · {data.hours} h of burst firing per run · {cal?'calibrated rates':'default rates'}</p></div><div className="toggle"><button onClick={()=>save(`dopamine-lab-p187s-sweep${rates==='calibrated'?'-calibrated':''}.json`,JSON.stringify(data))}>Export sweep</button></div></div><div className="inset">
  <p className="warning">A sensitivity map, not a prediction. P187S is represented only as a lower fraction f of working NQO1 (f = 1 is wild type). Whether f matters at all depends on an unmeasured rate: NQO1 reducing dopamine-o-quinone. Its established substrate is aminochrome, which is under 0.01% of quinone fate in this model. {cal?'VMAT2, MAO, ALDH and autoxidation use the fitted values from the Calibration tab; the damage rates are still uncalibrated':'Injury rates and pool sizes are uncalibrated'}, damage is in generated equivalents, and nothing here describes people who carry the variant.</p>
  <div className="controls-row" style={{display:'flex',gap:16,flexWrap:'wrap',margin:'12px 0'}}>
   <label>Rates<br/><select aria-label="Rates" value={rates} onChange={e=>setRates(e.target.value)}><option value="default">Default (uncalibrated)</option><option value="calibrated">Calibrated VMAT2, MAO, ALDH, autoxidation</option></select></label>
   <label>NQO1 rate on dopamine-o-quinone (assumed)<br/><select aria-label="NQO1 rate on dopamine-o-quinone" value={q} onChange={e=>setQ(+e.target.value)}>{data.nqoQ.map(v=><option key={v} value={v}>{v===0?'0 (aminochrome only; established substrate)':`${v}× the GSH route`}</option>)}</select></label>
   <label>Region<br/><select aria-label="Region" value={region} onChange={e=>setRegion(e.target.value)}>{regions.map(([k,l])=><option key={k} value={k}>{l}</option>)}</select></label>
   <label>Quantity at {data.hours} h<br/><select aria-label="Quantity" value={key} onChange={e=>setKey(e.target.value)}>{keys.map(([k,l])=><option key={k} value={k}>{l}</option>)}</select></label>
  </div>
  <div className="table-scroll"><table><thead><tr><th>Stressors</th><th>Wild type vs unstressed wild type</th>{data.fractions.map(f=><th key={f}>f = {f}</th>)}<th>Divergence boundary (10% above wild type)</th>{slow&&<th>Same boundary, three-volume model</th>}</tr></thead><tbody>
   {rows.map((r,j)=><tr key={r.label}><td>{r.label}</td><td>×{fmt(r.stress)}</td>{r.points.map(p=><td key={p.f}>{Number.isFinite(p.ratio)?'×'+p.ratio.toFixed(3):'not run'}</td>)}<td>{edge(r.boundary)}</td>{slow&&<td>{edge(slow[j].boundary)}</td>}</tr>)}
  </tbody></table></div>
  <p className="caption">Columns f = … give the selected quantity relative to wild type under the same stressors. The boundary is the largest f at which it is 10% above wild type, interpolated in log f between sweep points; "none" means no swept fraction reaches 10%. {q===0?'With the quinone route off, only f = 0.02 and f = 1 were run on the tree, so the chart shows two points per row with no line.':''} Reactive iron at 3× is an assumed level.</p>
  <p className="note"><strong>No tipping point in these runs.</strong> For total damage, the mutant-to-wild-type ratio changes smoothly with f and barely changes over time ({drift}). Across all {tree.length} tree runs, mean bouton GSH moves less than {swing('g')}% from its starting level at any recorded time, and NADPH less than {swing('nad')}%. No pool collapses and nothing runs away, so the "boundary" above is only where a smooth curve crosses 10%. {cal?'':'Individual components can move the other way: oxidative damage in boutons is lower in the mutant at rate 1×.'}</p>
  {cal&&<p className="note"><strong>With calibrated rates the mutant is invisible in total damage.</strong> Whole-neuron total damage here is {(100*wt0.bl/wt0.b).toFixed(1)}% DOPAL adducts, which NQO1 does not touch; quinone adducts are {(100*wt0.bq/wt0.b).toPrecision(2)}% of it. Select "Quinone protein adducts" to see that the mutant still raises that component by a similar proportion as with default rates. The DOPAL share rests on the assumed DOPAL-to-protein rate.</p>}
  <div style={{height:300,minWidth:0}} role="img" aria-label="Selected quantity relative to wild type against working NQO1 fraction"><ResponsiveContainer width="100%" height="100%"><LineChart data={chart} margin={{top:12,right:18,bottom:22,left:12}}><CartesianGrid stroke="var(--border)" strokeDasharray="3 3"/><XAxis dataKey="f" type="number" scale="log" domain={[data.fractions[0],1]} ticks={data.fractions} label={{value:'Working NQO1 fraction f (log scale)',position:'insideBottom',offset:-14}} tick={{fontSize:11}}/><YAxis domain={[lo=>Math.min(lo,.98),hi=>Math.max(hi,1.12)]} tickFormatter={v=>'×'+v.toFixed(2)} width={58} tick={{fontSize:11}}/><Tooltip formatter={v=>'×'+(+v).toFixed(3)} labelFormatter={v=>'f = '+v}/><Legend verticalAlign="top" wrapperStyle={{fontSize:10}}/><ReferenceLine y={1.1} stroke="var(--text-muted)" strokeDasharray="4 4"/>{rows.map((r,j)=><Line key={r.label} dataKey={'c'+j} name={r.label} stroke={colors[j]} dot={{r:2}} isAnimationActive={false}/>)}</LineChart></ResponsiveContainer></div>
  <p className="caption">Dashed line: 10% above wild type. {slow?`The three-volume column repeats the sweep with the hours-to-days model (soma, dendrite and bouton as well-mixed volumes, mean firing, bouton value), to show where dropping diffusion and individual spikes changes the answer.`:''}</p>
 </div></section></>;
}
