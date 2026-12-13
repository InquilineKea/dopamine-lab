import test from 'node:test';
import assert from 'node:assert/strict';
import {geometry,solveTree,workspace,simulate,defaults,reach,fields} from './model.js';
const relative=(a,b)=>Math.abs(a-b)/Math.max(Math.abs(b),1e-12);
test('finite-volume tree diffusion conserves total amount and nonnegativity',()=>{
 const g=geometry(),w=workspace(g.n),c=new Float64Array(g.n),zero=new Float64Array(g.n),out=new Float64Array(g.n);c[g.n-1]=100;
 const amount=a=>a.reduce((t,x,i)=>t+x*g.volume[i],0),before=amount(c);
 for(let j=0;j<100;j++){solveTree(g,c,zero,zero,1000,.25,out,w);c.set(out);}
 assert.ok(relative(amount(c),before)<1e-10);assert.ok(c.every(x=>x>=0&&Number.isFinite(x)));
});
test('uniform concentration and exact local backward-Euler reaction',()=>{
 const g=geometry(),w=workspace(g.n),c=new Float64Array(g.n).fill(2),source=new Float64Array(g.n).fill(3),sink=new Float64Array(g.n).fill(4),out=new Float64Array(g.n);
 solveTree(g,c,source,sink,200,.25,out,w);for(const x of out)assert.ok(Math.abs(x-1.375)<1e-10);
});
test('baseline exactly reproduces the matched default run',()=>{
 const a=simulate({}, {frames:false}),b=simulate(defaults,{frames:false});assert.deepEqual(a.series,b.series);assert.ok(a.final.b>0);
});
test('high dopamine and low VMAT increase damage under reference assumptions',()=>{
 const a=simulate({}, {frames:false}),more=simulate({load:3},{frames:false}),low=simulate({vmat:.2},{frames:false});
 assert.ok(more.final.b>a.final.b);assert.ok(low.final.b>a.final.b);
 console.log('Endpoint burden: baseline / synthesis 3x / VMAT .2x',a.final.b,more.final.b,low.final.b);
});
test('route-specific defenses have expected directional effects',()=>{
 const p={load:3,vmat:.3},a=simulate(p,{frames:false});
 const nq=simulate({...p,nqo:0},{frames:false}),al=simulate({...p,aldh:0},{frames:false}),prx=simulate({...p,prx:0},{frames:false});
 assert.ok(nq.final.a>a.final.a);assert.ok(nq.final.bq>a.final.bq);assert.ok(al.final.bl>a.final.bl);assert.ok(prx.final.bh>a.final.bh);
 const repair=simulate({...p,repair:8},{frames:false});assert.ok(repair.final.b<a.final.b);
});
test('all modeled states stay finite and nonnegative under severe perturbation',()=>{
 const r=simulate({load:6,vmat:0,leak:8,gsh:0,regen:0,nqo:0,aldh:0,prx:0,gpx:0,cat:0,energy:0,feedback:1,iron:5});
 for(const frame of r.frames)for(const [key,a] of Object.entries(frame))for(const x of a)assert.ok(Number.isFinite(x)&&x>=0,`${key}: ${x}`);
 for(const frame of r.frames)for(const key of ['atp','nad'])assert.ok(frame[key].every(x=>x<=1.00001));
});
test('temporal refinement changes endpoint burden by less than 2%',()=>{
 const p={load:3,vmat:.3,leak:3,nqo:.03};const a=simulate(p,{dt:.25,frames:false}),b=simulate(p,{dt:.125,frames:false});
 const e=relative(a.final.b,b.final.b);console.log('Time refinement relative difference',e);assert.ok(e<.02);
});
test('spatial refinement preserves geometry and converges endpoint bouton burden',()=>{
 const g=geometry(2),h=geometry(1);assert.ok(relative(g.totalVolume,h.totalVolume)<.002);
 const p={load:3,vmat:.3,source:'boutons'};const a=simulate(p,{dx:2,frames:false}),b=simulate(p,{dx:1,frames:false});
 const e=relative(a.final.b,b.final.b);console.log('Space refinement relative difference',e);assert.ok(e<.05);
});
test('damage route accounting closes and turnover is a sink',()=>{
 const r=simulate({load:3,vmat:.3}),f=r.flux;
 const generated=f.qAdduct+f.aAdduct+f.lAdduct+f.hDamage;
 assert.ok(relative(generated-f.turnover,r.final.whole)<1e-8);
 for(const m of r.series)assert.ok(relative(m.bq+m.bl+m.bh,m.b)<1e-8);
});
test('analytic reach responds to diffusion and detoxification',()=>{
 const a=reach(),b=reach({...defaults,diffusion:4}),c=reach({...defaults,nqo:0});assert.ok(Math.abs(b[0].L/a[0].L-2)<1e-10);assert.ok(c[1].L>a[1].L);
});
