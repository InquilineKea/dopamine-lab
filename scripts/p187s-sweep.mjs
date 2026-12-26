// P187S sweep on the reconstructed-tree reaction–diffusion model (not the three-volume hours model).
// Usage: node scripts/p187s-sweep.mjs [hours=6] [workers=7] [out=src/p187s.json] [calibrated=0]
// calibrated=1 uses the fitted VMAT2, MAO, ALDH and autoxidation rates (src/calibrationFit.js); damage rates stay uncalibrated.
// Every run: burst firing, extended mechanisms and stoichiometric ledger on, no recovery.
import {fork} from 'node:child_process';import {writeFileSync} from 'node:fs';import {fileURLToPath} from 'node:url';
import {simulate,simulateSlow,defaults,geometry} from '../src/model.js';
export const FRACTIONS=[.02,.05,.15,.4,1],NQOQ=[0,.1,1];
// Stressor levels: GSH and VMAT2 are the spec's; the 3× reactive iron pool is an assumption.
export const STRESS={gsh:{gsh:.5},vmat:{vmat:.75},iron:{iron:3}};
export const combos=[[],['gsh'],['vmat'],['iron'],['gsh','vmat'],['gsh','iron'],['vmat','iron'],['gsh','vmat','iron']];
export const params=(f,q,combo,calibrated=0)=>({...defaults,calibrated,firing:'burst',extended:1,ledger:1,recovery:0,nqo:f,nqoQ:q,...Object.assign({},...combo.map(k=>STRESS[k]))});
const regions=['soma','dendrite','axon','bouton'],keys=['b','bq','bl','bh','g','gsx','gssg','nad','atp','mito','q','a','h','c','v','freeFe'];
function regional(geom,s){const o={};for(const r of [...regions,'all']){let vol=0;const m=Object.fromEntries(keys.map(k=>[k,0]));
 for(let i=0;i<geom.n;i++)if(r==='all'||geom.nodes[i].region===r){vol+=geom.volume[i];for(const k of keys)m[k]+=s[k][i]*geom.volume[i];}
 if(vol){for(const k of keys)m[k]/=vol;o[r]=m;}}return o;}
export function one(job,hours){
 const p={...params(job.f,job.q,job.combo,job.cal||0),duration:hours*3600};
 if(job.slow){const r=simulateSlow(p,{hours});return {...job,final:{b:r.final.b,g:r.final.g,nad:r.final.nad,atp:r.final.atp,mito:r.final.mito},series:r.series.filter((_,k)=>k%20===0).map(m=>({hour:m.hour,b:m.b,g:m.g}))};}
 const r=simulate(p,{frames:false,state:true});
 return {...job,final:regional(r.geom,r.state),flux:Object.fromEntries(Object.entries(r.flux).filter(([k])=>k!=='cycle')),series:r.series.filter((_,k,all)=>k%5===0||k===all.length-1).map(m=>({hour:m.t/3600,b:m.b,g:m.g,nad:m.nad,atp:m.atp,mito:m.mito,q:m.q}))};
}
if(process.argv[1]===fileURLToPath(import.meta.url)){
 if(process.send){process.on('message',({job,hours})=>process.send(one(job,hours)));}
 else{
  const hours=+process.argv[2]||6,workers=+process.argv[3]||7,out=process.argv[4]||'src/p187s.json',cal=+process.argv[5]?1:0,jobs=[];
  // With the NQO1→quinone route off, only the two extreme fractions are run on the tree.
  for(const combo of combos)for(const q of NQOQ)for(const f of q?FRACTIONS:[.02,1])jobs.push({f,q,combo,cal});
  if([1,6,24,72].includes(hours))for(const combo of combos)for(const q of NQOQ)for(const f of FRACTIONS)jobs.push({f,q,combo,cal,slow:true});
  const results=[],t0=Date.now();let next=0,active=0;
  await new Promise(done=>{for(let k=0;k<workers;k++){const c=fork(fileURLToPath(import.meta.url));const give=()=>{if(next<jobs.length){active++;c.send({job:jobs[next++],hours});}else{c.kill();if(!active)done();}};
   c.on('message',r=>{results.push(r);active--;console.log(results.length+'/'+jobs.length,((Date.now()-t0)/1000).toFixed(0)+'s');give();});give();}});
  const g=geometry(2,defaults.neuron);
  results.sort((a,b)=>(a.slow?1:0)-(b.slow?1:0)||combos.findIndex(c=>c.join()===a.combo.join())-combos.findIndex(c=>c.join()===b.combo.join())||a.q-b.q||a.f-b.f);
  writeFileSync(out,JSON.stringify({hours,calibrated:cal,neuron:defaults.neuron,nodes:g.n,dx:2,dt:.25,fractions:FRACTIONS,nqoQ:NQOQ,stress:STRESS,runs:results},(k,v)=>typeof v==='number'?+v.toPrecision(6):v));
  console.log('wrote',out,results.length);
 }
}
