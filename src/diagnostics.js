// Per-run regime diagnostics (spec section 4). Every value is derived from a finished run; none is fitted.
// Units: µm, s, µM. Bouton values are volume-weighted bouton means from the run's sampled series.
import {fields,quinoneRates,quinoneSinks} from './model.js';
import {R,phaseFactors} from './redox.js';
import {screening} from './tissue.js';
// Varicosity radius from the Phase 2 spec (r_var = 0.35 µm); an assumed length scale, not read from the reconstruction.
export const VAR={r:.35};
const qt=(a,f)=>{const s=[...a].sort((x,y)=>x-y);return s.length?s[Math.min(s.length-1,Math.floor(f*s.length))]:NaN;};
export const regime=Da=>!(Da>=0)?'not defined':Da<.1?'well mixed: the quinone leaves a varicosity before it reacts':Da>10?'local: the quinone reacts inside the varicosity where it forms':'intermediate: reaction and escape by diffusion are comparable';
export function diagnostics(run){
 const p=run.params,s=run.series,first=s[0];
  // State at the end of the challenge: the snapshot simulate() takes there, else interpolated between the stored samples around it.
  const end=run.challengeEnd||(()=>{const i=s.findIndex(m=>m.t>=p.duration-1e-9);if(i<=0)return s[Math.max(i,0)]||s.at(-1);const a=s[i-1],b=s[i],f=(p.duration-a.t)/(b.t-a.t);return Object.fromEntries(Object.keys(b).map(k=>[k,a[k]+f*(b[k]-a[k])]));})();
  // Extended redox scales the sinks as step() does: condensates slow the GSH and protein routes, induced defenses raise NQO1. Evaluated at bouton means.
  const ph=p.extended?phaseFactors(end.synDrop||0,p):{gsh:1,protein:1},gain=p.extended?1+R.defenseGain*p.nrf2*(end.defense||0):1;
 // Extracellular: DAT screening length and the spike-resolved 4 s window of striatal dopamine.
 const ecs=(run.electro?.ecs||[]).map(r=>r.e),p50=qt(ecs,.5),p995=qt(ecs,.995);
 // Quinone Damköhler numbers Da = k r² / D for the assumed NQO1 route on the quinone and for all sinks together, at the bouton GSH and NADPH at the end of the challenge.
 // Use the solver's exact diffusion coefficient and route-specific adduction multiplier (not its rounded free-solution estimate).
 const D=fields.q.diff*p.diffusion,kq=quinoneRates(p.ph),sinks=(k=>({...k,qg:k.qg*ph.gsh,qp:k.qp*ph.protein*p.quinoneAdduct}))(quinoneSinks(p,end.g,kq)),kNqo=p.ledger?p.nqoQ*kq.gsh*2000*p.nqo*gain*end.nad:0,
  kAll=Object.values(sinks).reduce((a,b)=>a+b,0)+kNqo,r2=VAR.r*VAR.r;
 // GSH: time for bouton GSH to fall to half its value at the start of the run. If it does not within the run, the net loss rate over the challenge is extrapolated linearly.
 const g0=first.g;let cross=null;if(g0>0)for(let i=1;i<s.length;i++)if(s[i].g<=.5*g0){const a=s[i-1],b=s[i];cross=a.t+(a.g-.5*g0)/(a.g-b.g)*(b.t-a.t);break;}
 const rate=p.duration>0?(g0-end.g)/p.duration:0,projected=!(g0>0)?NaN:rate>0?.5*g0/rate:Infinity;
 let nadir=first;for(const m of [...s,end])if(m.atp<nadir.atp)nadir=m;
 const last=s.at(-1);
 return {
  lDAT:screening(p.dat),peakToTonic:p50>0?p995/p50:NaN,ecsP50:p50,ecsP995:p995,
  rVar:VAR.r,DQ:D,kNqo,kAll,DaNqo:kNqo*r2/D,DaAll:kAll*r2/D,regime:regime(kAll*r2/D),reachQ:Math.sqrt(D/kAll),
  qPeak:Math.max(...s.map(m=>m.q)),
  gsh0:g0,gshDefined:g0>0,gshMin:Math.min(...s.map(m=>m.g)),tauGSH:cross,tauGSHProjected:cross===null?projected:cross,gshCrossed:cross!==null,gshRate:rate,tauGSHOverChallenge:(cross===null?projected:cross)/p.duration,
  atpNadir:nadir.atp,atpNadirTime:nadir.t,atpStart:first.atp,
  dQuinone:last.bq,dDopal:last.bl,dOxidative:last.bh,dTotal:last.b,dopalOverQuinone:last.bq>0?last.bl/last.bq:NaN
 };
}
// Flat row for CSV/JSON logs.
export const diagnosticRow=run=>{const d=diagnostics(run);return Object.fromEntries(Object.entries(d).map(([k,v])=>[k,typeof v==='number'&&!Number.isFinite(v)?null:v]));};
