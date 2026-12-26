// Analysis of the precomputed P187S sweep (scripts/p187s-sweep.mjs → src/p187s.json).
// f is the fraction of NQO1 that is working holoenzyme; f = 1 is wild type.
import {defaults} from './model.js';
import {calibration} from './calibrationFit.js';
export const FRACTIONS=[.02,.05,.15,.4,1],NQOQ=[0,.1,1];
// Stressor levels: GSH and VMAT2 are the spec's; the 3× reactive iron pool is an assumption.
export const STRESS={gsh:{gsh:.5},vmat:{vmat:.75},iron:{iron:3}};
export const combos=[[],['gsh'],['vmat'],['iron'],['gsh','vmat'],['gsh','iron'],['vmat','iron'],['gsh','vmat','iron']];
export const params=(f,q,combo,calibrated=0)=>({...defaults,calibrated,firing:'burst',extended:1,ledger:1,recovery:0,nqo:f,nqoQ:q,...Object.assign({},...combo.map(k=>STRESS[k]))});
const regions=['soma','dendrite','axon','bouton'],keys=['b','bq','bl','bh','g','gsx','gssg','nad','atp','mito','q','a','h','c','v','freeFe'];
export function regional(geom,s){const o={};for(const r of [...regions,'all']){let vol=0;const m=Object.fromEntries(keys.map(k=>[k,0]));
 for(let i=0;i<geom.n;i++)if(r==='all'||geom.nodes[i].region===r){vol+=geom.volume[i];for(const k of keys)m[k]+=s[k][i]*geom.volume[i];}
 if(vol){for(const k of keys)m[k]/=vol;o[r]=m;}}return o;}
// One live case for the tab: the chosen mutant fraction and wild type under identical settings, on the same
// reconstructed-tree model and settings as the precomputed sweep but for `minutes` instead of 6 h.
export const LIVE_MINUTES=[5,10,30,60];
export function liveCase({f,q,combo,calibrated=0,minutes=10},simulate,progress=()=>{}){
 const run=(frac,label)=>{progress(label);const r=simulate({...params(frac,q,combo,calibrated),duration:minutes*60},{frames:false,state:true});return regional(r.geom,r.state);};
 const wt=run(1,'Wild type (f = 1)…'),mutant=run(f,`Mutant (f = ${f})…`);
 return {f,q,combo,calibrated,minutes,wt,mutant};
}
// DOPAL-to-protein rate m (multiple of the model's 0.001 s⁻¹): the stored runs are rescaled, not rerun.
// Damage does not feed back in these runs, so only the DOPAL-adduct pool changes. With calibrated rates the total DOPAL
// clearance is pinned by the fitted DOPAL level (ALDH gives way, `dopalHold`), so the pool scales close to m, up to DOPAL_MAX where
// ALDH would reach zero. With default rates ALDH (0.4 s⁻¹) dominates clearance and the DOPAL level falls slightly as m rises.
export const DOPAL_MULT=[0,1e-4,.01,.1,1,4],DOPAL_MAX=1+.4*calibration.fit.aldh/.001;
export const dopalScale=(m,calibrated)=>calibrated?m:m*.401/(.4+.001*m);
export const rescale=(v,m,calibrated)=>{const bl=v.bl*dopalScale(m,calibrated);return {...v,bl,b:v.bq+bl+v.bh};};
// For each DOPAL rate: wild-type damage shares (unstressed, NQO1 rate 1×) and, per NQO1 rate, the range across stressor
// combinations of mutant (lowest swept f) / wild-type total damage.
export function ranges(data,region='all'){
 const cal=!!data.calibrated,f=data.fractions[0],tree=data.runs.filter(r=>!r.slow),list=[];for(const r of tree)if(!list.some(c=>same(c,r.combo)))list.push(r.combo);
 return DOPAL_MULT.map(m=>{const v=(combo,q,fr)=>rescale(pick(data,{combo,q,f:fr}).final[region],m,cal),w=v([],1,1);
  return {m,share:{bl:w.bl/w.b,bq:w.bq/w.b,bh:w.bh/w.b},ratio:data.nqoQ.map(q=>{const x=list.map(c=>v(c,q,f).b/v(c,q,1).b);return {q,min:Math.min(...x),max:Math.max(...x)};})};});
}
export const comboLabel=c=>c.length?c.map(k=>({gsh:'GSH 50%',vmat:'VMAT2 75%',iron:'Reactive iron 3×'})[k]).join(' + '):'No added stressor';
const same=(a,b)=>a.join()===b.join();
export const pick=(data,{combo,q,f,slow=false})=>data.runs.find(r=>!!r.slow===slow&&same(r.combo,combo)&&r.q===q&&r.f===f);
const value=(r,region,key)=>r?(r.slow?r.final[key]:r.final[region]?.[key]):NaN;
// Largest working fraction at which the value differs from wild type by at least `threshold`
// (ratio ≥ threshold), interpolated in log f between the two bracketing sweep points.
// Returns {f} for a crossing, {below:true} if even the lowest fraction stays under it.
export function boundary(points,threshold=1.1){
 const p=points.filter(x=>Number.isFinite(x.ratio)).sort((a,b)=>b.f-a.f);
 for(let k=1;k<p.length;k++)if(p[k].ratio>=threshold&&p[k-1].ratio<threshold){
  const a=Math.log(p[k].f),b=Math.log(p[k-1].f),w=(threshold-p[k].ratio)/(p[k-1].ratio-p[k].ratio);return {f:Math.exp(a+w*(b-a))};}
 return {below:true,max:Math.max(...p.map(x=>x.ratio))};
}
export function manifold(data,{q,region='all',key='b',slow=false,threshold=1.1}){
 const none=value(pick(data,{combo:[],q,f:1,slow}),region,key);
 const combos=[];for(const r of data.runs)if(!combos.some(c=>same(c,r.combo)))combos.push(r.combo);
 return combos.map(combo=>{const wt=value(pick(data,{combo,q,f:1,slow}),region,key);
  const points=data.fractions.map(f=>{const v=value(pick(data,{combo,q,f,slow}),region,key);return {f,value:v,ratio:v/wt};});
  return {combo,label:comboLabel(combo),wt,stress:wt/none,points,boundary:boundary(points,threshold)};});
}
