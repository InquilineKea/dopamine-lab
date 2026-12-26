import React from 'react';
import {calibration as cal} from './calibrationFit.js';
import {targets} from './calibration.js';
const mult=x=>!Number.isFinite(x)?'—':x>=100?x.toFixed(0):x>=1e-4?+x.toPrecision(3)+'':x.toExponential(1);
const sig=x=>!Number.isFinite(x)?'—':x===0?'0':Math.abs(x)>=100?x.toFixed(0):Math.abs(x)>=.01?+x.toPrecision(3)+'':x.toExponential(1).replace('e-','×10⁻').replace(/⁻(\d+)/,(_,d)=>'⁻'+[...d].map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[c]).join(''));
const range=a=>`${sig(a[0])} to ${sig(a[1])}`;
const save=(name,body)=>{const a=document.createElement('a'),u=URL.createObjectURL(new Blob([body],{type:'application/json'}));a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),1000);};
const b=cal.before,a=cal.after,f=cal.fit;
// One row per target: published value, model before and after, and what the comparison can and cannot show.
const model={
 cSoma:[sig(b.cSoma),sig(a.cSoma)],store:[sig(b.store),sig(a.store)],dopal:[sig(b.dopal),sig(a.dopal)],
 kox:['1000',sig(1e6*.001*f.ox)],turnover:[sig(b.turnover),sig(a.turnover)],cysLife:[range(b.cysLife),range(a.cysLife)],
 nmOx:[sig(1e6*b.oxFlux),sig(1e6*a.oxFlux)]};
const published=t=>t.id==='store'?`${sig(cal.refStore)} (reference state)`:t.id==='turnover'?'16 to 46 nmol/g tissue/h':t.id==='cysLife'?'not measured':t.id==='nmOx'?range(cal.nmFlux.map(x=>1e6*x)):(t.bound==='upper'?'below ':'')+sig(t.value);
const uses={fit:'Fitted',set:'Set directly',check:'Check only'};
const rates=[['VMAT2 uptake','vmat','Somatic cytosolic dopamine at the detection limit'],['MAO rate','mao','Bouton store kept at its reference size'],['ALDH clearance','aldh','Bouton DOPAL at 3% of dopamine'],['Autoxidation constant','ox','Buffer measurement, set directly']];
const dmg=[['bq','Quinone protein adducts'],['bl','DOPAL protein adducts'],['bh','Oxidative protein damage'],['b','Total']];
export function CalibrationTab({on,onToggle}){
 return <>
 <section className="panel"><div className="panel-heading"><div><h2>Calibration against published measurements</h2><p>Reference neuron at rest · reconstructed-tree reaction–diffusion model · fitted offline by <code>scripts/calibrate.mjs</code></p></div><div className="toggle"><button onClick={onToggle} aria-pressed={!!on}>{on?'Calibrated rates are on':'Turn calibrated rates on'}</button><button onClick={()=>save('dopamine-lab-calibration.json',JSON.stringify({targets,...cal}))}>Export</button></div></div><div className="inset">
  <p className="warning">Three rates are fitted and one is set from a buffer measurement. Everything else, including every protein-damage rate, is still an assumption, so damage stays in generated equivalents and is not measured protein loss. The measurements come from cultured mouse neurons, rat and post-mortem human tissue and buffer chemistry; mapping each onto one model neuron is an assumption stated per row. Nothing here predicts medication, supplement or clinical outcomes.</p>
  <div className="table-scroll"><table><thead><tr><th>Quantity</th><th>Published</th><th>Model, default rates</th><th>Model, calibrated rates</th><th>Role</th><th>Source and preparation</th></tr></thead><tbody>
   {targets.map(t=><tr key={t.id}><td>{t.label} ({t.unit})</td><td>{published(t)}</td><td>{model[t.id][0]}</td><td>{model[t.id][1]}</td><td>{uses[t.use]}{t.fits?` → ${t.fits}`:''}</td><td>{t.url?<a href={t.url} target="_blank" rel="noreferrer">{t.source}</a>:t.source}. {t.prep}.</td></tr>)}
  </tbody></table></div>
  <p className="caption">Model values are volume-weighted means at the end of a 600 s run at rest. Fitted quantities land within {sig(100*Math.max(Math.abs(a.cSoma/.1-1),Math.abs(a.store/cal.refStore-1),Math.abs(a.dopal/3-1)))}% of their targets; the fit uses mean firing and the run resolves spikes. Over a further 20 minutes they move by at most {sig(100*Math.max(...Object.values(cal.drift).map(Math.abs)))}%.</p>
  <h3>How each comparison is made</h3>
  <ul className="caption">{targets.map(t=><li key={t.id}><strong>{t.label}.</strong> {t.map}</li>)}</ul>
 </div></section>
 <section className="panel"><div className="panel-heading"><div><h2>Fitted rates</h2><p>Multipliers on the default rate constants, applied only when calibrated rates are on</p></div></div><div className="inset">
  <div className="table-scroll"><table><thead><tr><th>Rate</th><th>Calibrated / default</th><th>Determined by</th></tr></thead><tbody>
   {rates.map(([l,k,why])=><tr key={k}><td>{l}</td><td>×{mult(f[k])}</td><td>{why}</td></tr>)}
  </tbody></table></div>
  <p className="note"><strong>What is and is not identified.</strong> Cytosolic dopamine alone fixes only a combination of VMAT2 uptake and MAO; the two are separated by the added constraint that the store keeps its reference size, which is a modelling choice. The cytosolic value is an upper bound, so VMAT2 uptake could be higher still. The autoxidation constant is bracketed, not known: the buffer value is a lower bound, and building neuromelanin at the measured rate would need {sig(cal.nmFlux[0]/a.oxFlux)} to {sig(cal.nmFlux[1]/a.oxFlux)} times the calibrated oxidation flux even if every oxidized dopamine became pigment. Iron-catalysed and enzymatic oxidation are the likely difference and are not calibrated. The sidebar switch “Oxidation at neuromelanin bound” runs the higher end: the calibrated rates with oxidation raised {sig(cal.nmFlux[1]/a.oxFlux)}×, which is still ×{mult(f.ox*cal.nmFlux[1]/a.oxFlux)} of the default rate. This is the least oxidation that accounts for the pigment, not a ceiling: if only part of the oxidized dopamine ends as pigment, real oxidation is higher. Neither setting is a best estimate.</p>
 </div></section>
 <section className="panel"><div className="panel-heading"><div><h2>What calibration does to the damage proxy</h2><p>Bouton mean after 600 s at rest, µM damage equivalents</p></div></div><div className="inset">
  <div className="table-scroll"><table><thead><tr><th>Route</th><th>Default rates</th><th>Calibrated rates</th><th>Calibrated / default</th></tr></thead><tbody>
   {dmg.map(([k,l])=><tr key={k}><td>{l}</td><td>{sig(b.damage[k])}</td><td>{sig(a.damage[k])}</td><td>×{mult(a.damage[k]/b.damage[k])}</td></tr>)}
  </tbody></table></div>
  <p className="note"><strong>The ranking of routes flips, and it rests on an unmeasured rate.</strong> Quinone adducts fall because cytosolic dopamine and its oxidation constant both fall. DOPAL adducts rise because matching the tissue DOPAL level needs ALDH clearance about {sig(1/f.aldh)} times slower, while the DOPAL-to-protein rate (0.001 s⁻¹) is still an assumption. No published measurement found so far constrains that rate, the quinone or peroxide damage yields, or the 6 h protein turnover. Earlier results, including the P187S sweep, were computed with the default rates and are unchanged.</p>
 </div></section></>;
}
