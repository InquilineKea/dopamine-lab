// Run: node scripts/check-trajectory-atlas.mjs
// This is an independent readback of the companion's data against the source
// archives and derived display metrics, not an independent biological validation.
import fs from 'node:fs';
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {fileURLToPath} from 'node:url';
import {validate,pair,ratio,integral,measures} from '../public/trajectory-atlas.js';
const read=p=>fs.readFileSync(fileURLToPath(new URL('../'+p,import.meta.url)));
const b=JSON.parse(read('public/trajectory-atlas-data.json'));
assert.equal(validate(b),true);
const sourceHash=bytes=>createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex');
let pairs=0, samples=0, values=0;
for(const d of b.datasets){
 const bytes=read(d.source),raw=JSON.parse(bytes);
 assert.equal(sourceHash(bytes),d.blob,'Source blob changed; refresh and review companion asset');
 assert.equal(raw.hours,d.hours);assert.equal(raw.neuron,d.neuron);assert.equal(raw.nodes,d.nodes);assert.equal(raw.dx,d.dx);assert.equal(raw.dt,d.dt);
 const tree=raw.runs.filter(r=>!r.slow);
 assert.equal(tree.length,d.runs.length);
 for(let i=0;i<tree.length;i++){
  const source=tree[i],r=d.runs[i];
  assert.equal(r.f,source.f);assert.equal(r.q,source.q);assert.deepEqual(r.combo,source.combo);
  assert.deepEqual(r.series,source.series.map(s=>b.seriesKeys.map(k=>s[k])));
  assert.deepEqual(r.end,b.regions.map(region=>b.endKeys.map(k=>source.final[region]?.[k]??null)));
  const {exp,ref}=pair(d,r);assert.equal(exp.series.at(-1)[1],exp.end[3][0]);
  for(let k=1;k<b.seriesKeys.length;k++){
   const m=measures(exp.series,k),n=measures(ref.series,k);
   assert.ok(Number.isFinite(m.auc-n.auc));if(r.f===1){assert.equal(m.end,n.end);assert.equal(m.auc,n.auc);}
  }
  pairs++;samples+=r.series.length;values+=r.series.length*b.seriesKeys.length+r.end.length*b.endKeys.length;
 }
 const off=d.runs.filter(r=>r.q===0);
 assert.ok(off.every(r=>[.02,1].includes(r.f)));
}
assert.equal(ratio(0,0),null);assert.equal(ratio(1,0),null);assert.equal(ratio(0,2),0);
assert.equal(integral([[0,2],[.5,4],[2,4]],1),7.5);
assert.throws(()=>integral([[0,2],[0,5]],1));
assert.equal(measures([[0,1],[.5,2],[2,1]],1).maxTime,.5);
console.log(JSON.stringify({pairs,samples,sourceValuesChecked:values,irregularTrapezoid:'PASS',matchedReferenceInvariance:'PASS',zeroDenominator:'PASS',missingIntermediateFractions:'PASS'}));
