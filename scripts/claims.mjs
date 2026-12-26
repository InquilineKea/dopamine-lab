// Lists the named conclusions and whether each holds against the stored runs. Exits 1 if any fails.
// Usage: node scripts/claims.mjs [m=1] [yq=1] [yh=1] [ox=1]   e.g. node scripts/claims.mjs m=0 yh=0.01
import {readFileSync} from 'node:fs';import {evaluate,BASE} from '../src/claims.js';import {calibration} from '../src/calibrationFit.js';
const show=x=>Array.isArray(x)?x.map(show).join(' to '):+x.toPrecision(4)+'';
const j=f=>JSON.parse(readFileSync(new URL('../src/'+f,import.meta.url)));
const w={...BASE,...Object.fromEntries(process.argv.slice(2).map(a=>a.split('=')).map(([k,v])=>[k,+v]))};
const out=evaluate({def:j('p187s.json'),cal:j('p187s-cal.json'),checks:{yields:j('p187s-yield-check.json'),nm:j('p187s-nm-check.json')},calibration},w);
for(const c of out)console.log((c.ok?'holds ':'FAILS ')+c.id.padEnd(40)+' '+show(c.value)+' '+(c.op==='in'?'in ['+c.limit.join(', ')+']':c.op+' '+c.limit));
const bad=out.filter(c=>!c.ok);console.log(bad.length?`${bad.length} of ${out.length} conclusions no longer hold: ${bad.map(c=>c.id).join(', ')}`:`All ${out.length} conclusions hold.`);process.exit(bad.length?1:0);
