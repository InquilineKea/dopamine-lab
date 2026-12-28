// P187S corner cases rerun with rested release, run-down and the D2 brake on, to compare with the stored sweeps (which use the constant release per spike).
// Usage: node scripts/p187s-rested.mjs [hours=6] [workers=7] [out=src/p187s-rested-check.json]
// Runs: working fraction 0.02 and 1; NQO1-on-quinone 0 and 1; no stressor and all three; default and calibrated rates; release = rundown, and rundown + d2.
import {fork} from 'node:child_process';import {writeFileSync} from 'node:fs';import {fileURLToPath} from 'node:url';
import {one} from './p187s-sweep.mjs';
const me=fileURLToPath(import.meta.url);
if(process.send)process.on('message',({job,hours})=>{const r=one(job,hours);delete r.series;process.send(r);});
else if(process.argv[1]===me){
 const hours=+process.argv[2]||6,workers=+process.argv[3]||7,out=process.argv[4]||'src/p187s-rested-check.json',jobs=[];
 for(const cal of [0,1])for(const extra of [{rundown:1},{rundown:1,d2:1}])for(const combo of [[],['gsh','vmat','iron']])for(const q of [0,1])for(const f of [.02,1])jobs.push({f,q,combo,cal,extra});
 const results=[],t0=Date.now();let next=0,active=0;
 await new Promise(done=>{for(let k=0;k<workers;k++){const c=fork(me);const give=()=>{if(next<jobs.length){active++;c.send({job:jobs[next++],hours});}else{c.kill();if(!active)done();}};
  c.on('message',r=>{results.push(r);active--;console.log(results.length+'/'+jobs.length,((Date.now()-t0)/1000).toFixed(0)+'s');give();});give();}});
 writeFileSync(out,JSON.stringify({hours,runs:results},(k,v)=>typeof v==='number'?+v.toPrecision(6):v));console.log('wrote',out);
}
