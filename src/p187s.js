// Analysis of the precomputed P187S sweep (scripts/p187s-sweep.mjs → src/p187s.json).
// f is the fraction of NQO1 that is working holoenzyme; f = 1 is wild type.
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
