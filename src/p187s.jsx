import React,{useState,useRef,useEffect} from 'react';
import {LineChart,Line,Legend,XAxis,YAxis,CartesianGrid,Tooltip,ResponsiveContainer,ReferenceLine} from 'recharts';
import base from './p187s.json';
import calibrated from './p187s-cal.json';
const sets={default:base,calibrated};
import {manifold,pick,comboLabel,combos,LIVE_MINUTES,ranges,DOPAL_MAX,dopalScale} from './p187s.js';
import check from './p187s-dopal-check.json';
import {spawn} from './spawn.js';
const colors=['#8fa3ad','#35c2b0','#e0a43a','#e36a5c','#7c8cf0','#b678d8','#d98a4a','#f04f7a'];
const regions=[['all','Whole neuron'],['soma','Soma'],['dendrite','Dendrites'],['axon','Axon'],['bouton','Boutons']].filter(([k])=>k==='all'||base.runs.some(r=>!r.slow&&r.final[k]));
const keys=[['b','Total protein damage proxy'],['bq','Quinone protein adducts'],['bl','DOPAL protein adducts'],['bh','Oxidative protein damage'],['gsx','GSH lost as exported conjugates'],['q','Dopamine-o-quinone']];
const fmt=x=>Number.isFinite(x)?x.toFixed(x>=10?1:2):'—';
const edge=b=>b.f?`f ≈ ${b.f.toFixed(2)}`:`none (at most ×${fmt(b.max)})`;
// Selections persist while the tab is unmounted.
const saved={q:1,region:'all',key:'b',rates:'default',f:.02,combo:0,minutes:10,live:null};
const pickRun=(runs,q,f)=>runs.find(r=>r.combo.length===3&&r.q===q&&r.f===f);
const save=(name,body)=>{const a=document.createElement('a'),u=URL.createObjectURL(new Blob([body],{type:'application/json'}));a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),1000);};
// Live run of one case: mutant and wild type on the tree model in a worker, for minutes instead of the sweep's 6 h.
function LiveCase({data,q,region,rates}){
 const [f,setF0]=useState(saved.f),[combo,setCombo0]=useState(saved.combo),[minutes,setMinutes0]=useState(saved.minutes),[live,setLive0]=useState(saved.live),[busy,setBusy]=useState(false),[progress,setProgress]=useState(''),[error,setError]=useState(null);
 const worker=useRef(null),seq=useRef(0),t0=useRef(0),[elapsed,setElapsed]=useState(0);
 const setF=v=>{saved.f=v;setF0(v);},setCombo=v=>{saved.combo=v;setCombo0(v);},setMinutes=v=>{saved.minutes=v;setMinutes0(v);},setLive=v=>{saved.live=v;setLive0(v);};
 const stop=()=>{worker.current?.terminate();worker.current=null;seq.current++;setBusy(false);setProgress('');};
 useEffect(()=>()=>{worker.current?.terminate();worker.current=null;},[]);
 useEffect(()=>{if(!busy)return;const h=setInterval(()=>setElapsed((performance.now()-t0.current)/1000),500);return()=>clearInterval(h);},[busy]);
 const run=()=>{stop();const id=++seq.current,w=worker.current=spawn();t0.current=performance.now();setElapsed(0);setBusy(true);setError(null);
  w.onmessage=({data:m})=>{if(m.id!==seq.current)return;if(m.type==='progress')setProgress(m.text);else{if(m.type==='p187sResult')setLive(m.result);else setError(m.message||'The run failed.');stop();}};
  w.onerror=e=>{setError(e.message||'The run failed.');stop();};
  w.postMessage({id,type:'p187s',params:{f,q,combo:combos[combo],calibrated:rates==='calibrated'?1:0,minutes}});};
 const same=live&&live.f===f&&live.q===q&&live.combo.join()===combos[combo].join()&&live.minutes===minutes&&!!live.calibrated===(rates==='calibrated');
 const pre=k=>{const m=pick(data,{combo:live.combo,q:live.q,f:live.f}),w=pick(data,{combo:live.combo,q:live.q,f:1});return m&&w?m.final[region]?.[k]/w.final[region]?.[k]:NaN;};
 const sci=x=>Number.isFinite(x)?(x!==0&&(Math.abs(x)<1e-3||Math.abs(x)>=1e4)?x.toExponential(2):x.toPrecision(4)):'—',ratio=x=>Number.isFinite(x)?'×'+x.toFixed(3):'—';
 return <section className="panel"><div className="panel-heading"><div><h2>Run one case now</h2><p>Solves the chosen mutant and its wild type in your browser on the same reconstructed-tree model and settings as the sweep, for minutes instead of {data.hours} h</p></div></div><div className="inset">
  <div className="controls-row" style={{display:'flex',gap:16,flexWrap:'wrap',margin:'12px 0',alignItems:'flex-end'}}>
   <label>Working NQO1 fraction f<br/><select aria-label="Working NQO1 fraction" value={f} disabled={busy} onChange={e=>setF(+e.target.value)}>{data.fractions.filter(x=>x<1).map(x=><option key={x} value={x}>{x}</option>)}</select></label>
   <label>Stressors<br/><select aria-label="Stressors" value={combo} disabled={busy} onChange={e=>setCombo(+e.target.value)}>{combos.map((c,k)=><option key={k} value={k}>{comboLabel(c)}</option>)}</select></label>
   <label>Simulated time<br/><select aria-label="Simulated time" value={minutes} disabled={busy} onChange={e=>setMinutes(+e.target.value)}>{LIVE_MINUTES.map(m=><option key={m} value={m}>{m} min (about {Math.round(m*2.2)} s to compute)</option>)}</select></label>
   <button onClick={run} disabled={busy}>{busy?'Running…':'Run this case'}</button>{busy&&<button onClick={stop}>Cancel</button>}
  </div>
  <p className="caption">Uses the NQO1 rate, sweep dataset (default or calibrated rates) and region selected above. Compute times are rough and depend on your device.</p>
  {busy&&<p className="note" role="status">{progress||'Starting…'} {elapsed.toFixed(0)} s elapsed</p>}
  {error&&<p className="warning" role="alert">{error}</p>}
  {live&&<><div className="table-scroll" style={same?undefined:{opacity:.55}}><table><thead><tr><th>Quantity ({regions.find(([k])=>k===region)?.[1]})</th><th>Wild type, {live.minutes} min</th><th>f = {live.f}, {live.minutes} min</th><th>Mutant / wild type, live at {live.minutes} min</th><th>Mutant / wild type, precomputed at {data.hours} h</th></tr></thead><tbody>
   {keys.map(([k,l])=>{const w=live.wt[region]?.[k],m=live.mutant[region]?.[k];return <tr key={k}><td>{l}</td><td>{sci(w)}</td><td>{sci(m)}</td><td>{ratio(m/w)}</td><td>{same?ratio(pre(k)):'—'}</td></tr>;})}
  </tbody></table></div>
  <p className="caption">{same?'':'These results are for earlier settings; run again to update. '}Last run: f = {live.f}, {comboLabel(live.combo)}, NQO1 rate {live.q}×, {live.calibrated?'calibrated':'default'} rates, {live.minutes} simulated minutes, computed in {live.seconds.toFixed(0)} s. Values are volume-weighted means in µM (damage in generated µM equivalents, not measured protein loss). The live ratio is the value at the end of the short run. Where a {data.hours} h result is available it may differ; a short run is not a substitute for the sweep. {live.q===0?'At rate 0 the sweep ran only f = 0.02 and f = 1, so other fractions have no precomputed value.':''}</p></>}
 </div></section>;
}
// Ranges over the two unmeasured rates: stored runs rescaled to other DOPAL-to-protein rates, across the swept NQO1 rates.
const pct=x=>x===0?'0%':x>.999&&x<1?'>99.9%':x<1e-4?(100*x).toExponential(1)+'%':(100*x).toPrecision(x<.01?2:3)+'%',span=r=>r.max.toFixed(3)===r.min.toFixed(3)?'×'+r.min.toFixed(3):`×${r.min.toFixed(3)} to ×${r.max.toFixed(3)}`;
// Largest relative error of the rescaled DOPAL-adduct pool against full runs at other DOPAL rates (scripts/dopal-check.mjs).
const checkError=(data,cal,region)=>Math.max(...check.runs.filter(r=>!!r.cal===cal).map(r=>{const base=pick(data,{combo:r.combo,q:r.q,f:r.f}).final[region];return Math.abs(base.bl*dopalScale(r.m,cal)/r.final[region].bl-1);}));
function Ranges({data,region,cal}){
 const rows=ranges(data,region),all=rows.flatMap(r=>r.ratio),lo=Math.min(...all.map(x=>x.min)),hi=Math.max(...all.map(x=>x.max)),err=checkError(data,cal,region),n=check.runs.filter(r=>!!r.cal===cal).length;
 return <section className="panel"><div className="panel-heading"><div><h2>Ranges over the two unmeasured rates</h2><p>DOPAL-to-protein rate × NQO1 rate on dopamine-o-quinone · mutant f = {data.fractions[0]} against wild type at {data.hours} h · {regions.find(([k])=>k===region)?.[1]} · {cal?'calibrated':'default'} rates</p></div></div><div className="inset">
  <div className="table-scroll"><table><thead><tr><th>DOPAL-to-protein rate (× model value)</th><th>DOPAL adducts, share of wild-type damage</th><th>Quinone adducts, share</th><th>Oxidative damage, share</th>{data.nqoQ.map(q=><th key={q}>Total damage, mutant / wild type, NQO1 rate {q}×</th>)}</tr></thead><tbody>
   {rows.map(r=><tr key={r.m}><td>{r.m===1?'1 (model value)':r.m}</td><td>{pct(r.share.bl)}</td><td>{pct(r.share.bq)}</td><td>{pct(r.share.bh)}</td>{r.ratio.map(x=><td key={x.q}>{span(x)}</td>)}</tr>)}
  </tbody></table></div>
  <p className="caption">Each total-damage cell is the range across the eight stressor combinations. Shares are for unstressed wild type at NQO1 rate 1×. Rows other than 1 are the stored runs with the DOPAL-adduct pool rescaled, not new runs: damage does not feed back on the chemistry here, and in the full check runs the quinone and oxidative pools and ATP move by under 1% in every region. {cal?`With calibrated rates the DOPAL level is fitted to a measurement, so a faster protein route is offset by slower ALDH; the protein route cannot exceed ${DOPAL_MAX.toFixed(1)}× before ALDH would be zero.`:'With default rates ALDH dominates DOPAL clearance, so the DOPAL level falls only slightly as the protein route speeds up.'} Checked against {n} full {check.hours} h runs at {[...new Set(check.runs.map(r=>r.m))].join(', ')}×: the largest difference of the rescaled pool in this region is {(100*err).toPrecision(2)}%.</p>
  <p className="note"><strong>{cal?'With calibrated rates the DOPAL rate does not decide whether the mutant matters.':'With default rates the upper end of the mutant effect shrinks as the DOPAL route grows, but does not vanish.'}</strong> Over DOPAL rates from 0 to {rows[rows.length-1].m}× and NQO1 rates from {data.nqoQ[0]} to {data.nqoQ[data.nqoQ.length-1]}×, total damage in the mutant is ×{lo.toFixed(3)} to ×{hi.toFixed(3)} of wild type. {cal?`Even with no DOPAL adducts at all, quinone adducts are only ${pct(rows[0].share.bq)} of damage: the rest is oxidative damage from peroxide, which NQO1 does not lower in this model. What would make the mutant visible is a much higher quinone-to-protein yield or a much lower peroxide yield, and neither is measured.`:'The upper end is set by the NQO1 rate on dopamine-o-quinone, which is unmeasured.'} The ranges cover only these two rates; the quinone and peroxide damage yields, the 6 h protein turnover and the 3× iron level are held at their assumed values.</p>
 </div></section>;
}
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
   <label>Sweep dataset (precomputed; independent of the sidebar)<br/><select aria-label="Rates" value={rates} onChange={e=>setRates(e.target.value)}><option value="default">Default (uncalibrated)</option><option value="calibrated">Calibrated VMAT2, MAO, ALDH, autoxidation</option></select></label>
   <label>NQO1 rate on dopamine-o-quinone (assumed)<br/><select aria-label="NQO1 rate on dopamine-o-quinone" value={q} onChange={e=>setQ(+e.target.value)}>{data.nqoQ.map(v=><option key={v} value={v}>{v===0?'0 (aminochrome only; established substrate)':`${v}× the GSH route`}</option>)}</select></label>
   <label>Region<br/><select aria-label="Region" value={region} onChange={e=>setRegion(e.target.value)}>{regions.map(([k,l])=><option key={k} value={k}>{l}</option>)}</select></label>
   <label>Quantity at {data.hours} h<br/><select aria-label="Quantity" value={key} onChange={e=>setKey(e.target.value)}>{keys.map(([k,l])=><option key={k} value={k}>{l}</option>)}</select></label>
  </div>
  <div className="table-scroll"><table><thead><tr><th>Stressors</th><th>Wild type vs unstressed wild type</th>{data.fractions.map(f=><th key={f}>f = {f}</th>)}<th>Divergence boundary (10% above wild type)</th>{slow&&<th>Same boundary, three-volume model</th>}</tr></thead><tbody>
   {rows.map((r,j)=><tr key={r.label}><td>{r.label}</td><td>×{fmt(r.stress)}</td>{r.points.map(p=><td key={p.f}>{Number.isFinite(p.ratio)?'×'+p.ratio.toFixed(3):'not run'}</td>)}<td>{edge(r.boundary)}</td>{slow&&<td>{edge(slow[j].boundary)}</td>}</tr>)}
  </tbody></table></div>
  <p className="caption">Columns f = … give the selected quantity relative to wild type under the same stressors. The boundary is the largest f at which it is 10% above wild type, interpolated in log f between sweep points; "none" means no swept fraction reaches 10%. {q===0?'With the quinone route off, only f = 0.02 and f = 1 were run on the tree, so the chart shows two points per row with no line.':''} Reactive iron at 3× is an assumed level.</p>
  <p className="note"><strong>No tipping point in these runs.</strong> For total damage, the mutant-to-wild-type ratio changes smoothly with f and barely changes over time ({drift}). Across all {tree.length} tree runs, mean bouton GSH moves less than {swing('g')}% from its starting level at any recorded time, and NADPH less than {swing('nad')}%. No pool collapses and nothing runs away, so the "boundary" above is only where a smooth curve crosses 10%. {cal?'':'Individual components can move the other way: oxidative damage in boutons is lower in the mutant at rate 1×.'}</p>
  {cal&&<p className="note"><strong>With calibrated rates the mutant is invisible in total damage.</strong> In unstressed wild type at rate 1×, whole-neuron total damage is {(100*wt0.bl/wt0.b).toFixed(1)}% DOPAL adducts, which NQO1 does not touch, and quinone adducts are {(100*wt0.bq/wt0.b).toPrecision(2)}% of it; across all {tree.length} tree runs the DOPAL share is at least {(Math.floor(1e3*Math.min(...tree.map(r=>r.final.all.bl/r.final.all.b)))/10).toFixed(1)}% and the quinone share at most {(100*Math.max(...tree.map(r=>r.final.all.bq/r.final.all.b))).toPrecision(2)}%. Select "Quinone protein adducts" to see that the mutant still raises that component by a similar proportion as with default rates. The DOPAL share rests on the assumed DOPAL-to-protein rate.</p>}
  <div style={{height:300,minWidth:0}} role="img" aria-label="Selected quantity relative to wild type against working NQO1 fraction"><ResponsiveContainer width="100%" height="100%"><LineChart data={chart} margin={{top:12,right:18,bottom:22,left:12}}><CartesianGrid stroke="var(--border)" strokeDasharray="3 3"/><XAxis dataKey="f" type="number" scale="log" domain={[data.fractions[0],1]} ticks={data.fractions} label={{value:'Working NQO1 fraction f (log scale)',position:'insideBottom',offset:-14}} tick={{fontSize:11}}/><YAxis domain={[lo=>Math.min(lo,.98),hi=>Math.max(hi,1.12)]} tickFormatter={v=>'×'+v.toFixed(2)} width={58} tick={{fontSize:11}}/><Tooltip formatter={v=>'×'+(+v).toFixed(3)} labelFormatter={v=>'f = '+v}/><Legend verticalAlign="top" wrapperStyle={{fontSize:10}}/><ReferenceLine y={1.1} stroke="var(--text-muted)" strokeDasharray="4 4"/>{rows.map((r,j)=><Line key={r.label} dataKey={'c'+j} name={r.label} stroke={colors[j]} dot={{r:2}} isAnimationActive={false}/>)}</LineChart></ResponsiveContainer></div>
  <p className="caption">Dashed line: 10% above wild type. {slow?`The three-volume column repeats the sweep with the hours-to-days model (soma, dendrite and bouton as well-mixed volumes, mean firing, bouton value), to show where dropping diffusion and individual spikes changes the answer.`:''}</p>
 </div></section>
 <Ranges data={data} region={region} cal={cal}/>
 <LiveCase data={data} q={q} region={region} rates={rates}/></>;
}
