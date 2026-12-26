// Full 6 h tree runs at other DOPAL-to-protein rates, to check the rescaling used in the P187S tab (src/p187s.js `rescale`).
// Usage: node scripts/dopal-check.mjs [hours=6] [workers=7] [out=src/p187s-dopal-check.json] [yields|nm]
// Calibrated runs hold total DOPAL clearance (dopalHold), so the fitted DOPAL level is unchanged; default-rate runs do not.
import {fork} from 'node:child_process';import {writeFileSync} from 'node:fs';import {fileURLToPath} from 'node:url';
import {one} from './p187s-sweep.mjs';
export const MULT=[1e-4,.01,4];
// Damage-yield checks (5th argument 'yields'): each yield alone at both ends of the shown range, then the corner where the mutant matters most.
// Oxidation at the neuromelanin-implied rate (5th argument 'nm'), calibrated only: alone, and where the mutant matters most.
export const NM=[{oxBound:1},{oxBound:1,dopalAdduct:1e-4,peroxideDamage:.01}];
export const YIELDS=[{quinoneAdduct:.1},{quinoneAdduct:100},{peroxideDamage:.01},{peroxideDamage:100},{dopalAdduct:1e-4,quinoneAdduct:10,peroxideDamage:.01}];
if(process.argv[1]===fileURLToPath(import.meta.url)){
 if(process.send){process.on('message',({job,hours})=>{const r=one(job,hours);process.send({f:r.f,q:r.q,combo:r.combo,cal:r.cal,...(job.yields?{m:job.extra.dopalAdduct??1,yq:job.extra.quinoneAdduct??1,yh:job.extra.peroxideDamage??1,...(job.extra.oxBound?{ox:1}:{})}:{m:job.extra.dopalAdduct}),final:r.final});});}
 else{
  const hours=+process.argv[2]||6,workers=+process.argv[3]||7,out=process.argv[4]||'src/p187s-dopal-check.json',jobs=[];
  const yields=process.argv[5]==='yields';
  if(process.argv[5]==='nm')for(const extra of NM)for(const combo of [[],['gsh','vmat','iron']])for(const f of [.02,1])jobs.push({f,q:1,combo,cal:1,yields:1,extra:{...extra,dopalHold:1}});
     else if(yields)for(const cal of [1,0])for(const extra of YIELDS)for(const combo of [[],['gsh','vmat','iron']])for(const f of [.02,1])jobs.push({f,q:1,combo,cal,yields:1,extra:{...extra,dopalHold:cal}});
  else for(const cal of [1,0])for(const m of MULT)for(const combo of [[],['gsh','vmat','iron']])for(const f of [.02,1])jobs.push({f,q:1,combo,cal,extra:{dopalAdduct:m,dopalHold:cal}});
  const results=[],t0=Date.now();let next=0,active=0;
  await new Promise(done=>{for(let k=0;k<workers;k++){const c=fork(fileURLToPath(import.meta.url));const give=()=>{if(next<jobs.length){active++;c.send({job:jobs[next++],hours});}else{c.kill();if(!active)done();}};
   c.on('message',r=>{results.push(r);active--;console.log(results.length+'/'+jobs.length,((Date.now()-t0)/1000).toFixed(0)+'s');give();});give();}});
  results.sort((a,b)=>b.cal-a.cal||a.m-b.m||(a.yq??1)-(b.yq??1)||(a.yh??1)-(b.yh??1)||a.combo.length-b.combo.length||a.f-b.f);
  writeFileSync(out,JSON.stringify({hours,runs:results},(k,v)=>typeof v==='number'?+v.toPrecision(6):v));console.log('wrote',out,results.length);
 }
}
