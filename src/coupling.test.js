import test from 'node:test';
import assert from 'node:assert/strict';
import {simulate,defaults,step,workspace,L} from './model.js';
import {T,trial,experiment} from './tissue.js';
import {exchangeFactory} from './coupling.js';

const base=simulate({duration:60,recovery:0,ledger:1},{frames:false,state:true});
const clone=s=>Object.fromEntries(Object.entries(s).map(([k,v])=>[k,v.slice()]));
const close=(a,b,tol=1e-7)=>assert.ok(Math.abs(a-b)<=tol,`${a} ≠ ${b}`);

test('PDE exchange replaces striatal release, uptake and loss; external DAT enters cytosol once',()=>{
 const g=base.geom,s=clone(base.state),w=workspace(g.n),dt=.02;
 for(const k of ['q','a','l','h'])s[k].fill(0);
 const p={...defaults,load:0,leak:0,vmat:0,mao:0,oxidation:0,diffusion:0};
 const before=clone(s),dat=3;
 step(g,s,p,dt,1,w,null,false,{dat,ecs:.1});
 for(let i=0;i<g.n;i++)if(g.zone[i]===1){
  close(s.c[i]-before.c[i],dat*g.up[i]*dt);
  close(s.v[i],before.v[i]);
  close(w.rel[i],0);close(w.dat[i],dat*g.up[i]);close(s.e[i],.1);
 }
});

test('each emitted quantum debits a finite store and experiment trials start independently',()=>{
 const factory=exchangeFactory(base,base),a=factory(),b=factory();
 const initial=base.final.v*a.report().representedVolume/T.alpha;
 const q1=a.release(1),q2=a.release(1);
 assert.ok(q1>q2&&q2>0);close(q1,b.release(1));
 const huge=factory(),all=huge.release(1e12);close(all,initial,1e-7);close(huge.release(1),0);
 close(huge.report().debited,all*T.alpha/T.cmol,1e-7);
 assert.equal(base.final.v,base.series.at(-1).v);
});

test('two-way transfer conserves mass through near field, grid, DAT return and ledger',()=>{
 const factory=exchangeFactory(base,base);
 const a=trial({tonicHz:2},{cloud:0,exchange:factory()}),b=trial({tonicHz:2},{cloud:0,exchange:factory()});
 assert.deepEqual(a,b);
 const x=a.exchange;
 close(x.debited,x.emitted);close(x.returned,x.removed);close(x.ecsResidual,0);close(x.pending,0);
 close(x.initialE+x.emitted,x.finalE+x.returned);
 close(x.datATP,L.atpPerDAT*x.returned);assert.ok(x.returned>0&&x.endC>x.startC&&x.endV<x.startV);
 const noDAT=trial({dat:0,tonicHz:2},{cloud:0,exchange:factory()}).exchange;
 close(noDAT.returned,0);close(noDAT.datATP,0);close(noDAT.ecsResidual,0);
 assert.ok(x.endC>noDAT.endC&&x.endV>noDAT.endV&&x.damageIncrement>noDAT.damageIncrement);
});

test('two-pool release uses only ready dopamine and blocks empty target hits',()=>{
 const s=clone(base.state);s.vr.fill(0);
 const two={...base,params:{...base.params,vesicle:'two',refill:0},state:s};
 const ref={...base,final:{...base.final,vr:10}};
 const x=trial({tonicHz:0,sync:1,rel:20,burstN:1},{cloud:0,exchange:exchangeFactory(two,ref)()});
 assert.equal(x.hit,0);assert.equal(x.released,0);assert.equal(x.exchange.emitted,0);
 const partial=clone(base.state);partial.vr.fill(1);
 const bridge=exchangeFactory({...two,state:partial},ref)();
 const before=bridge.report();bridge.release(1e12);assert.equal(bridge.report().endV,0);assert.ok(before.startV>0);
});

test('chemistry substep refinement and mapped volume sensitivity are explicit',()=>{
 const run=opts=>trial({tonicHz:2},{cloud:0,exchange:exchangeFactory(base,base,opts)()}).exchange;
 const a=run({}),fine=run({chemDt:.01}),large=run({boutonVolume:.4});
 assert.ok(Math.abs(a.endC/fine.endC-1)<.02);
 assert.ok(Math.abs(a.endV/fine.endV-1)<.02);
 assert.ok(Math.abs(a.damageIncrement/fine.damageIncrement-1)<.02);
 assert.ok(large.endC<a.endC);assert.ok(large.endV>a.endV);
 const row=experiment({trials:2,tonicHz:2},null,{exchangeFactory:exchangeFactory(base,base)});
 close(row.da,row.exchange.trials.reduce((s,r)=>s+r.emitted,0)/2);
});

test('simultaneous releases get equal quanta; DAT ATP follows what is returned',()=>{
 const f=exchangeFactory(base,base),a=f(),b=f(),q=a.release(1,12);
 assert.ok(q<b.release(1)*1.0000001&&q>0);
 const c=f();let sum=0;for(let i=0;i<12;i++)sum+=c.release(1);assert.ok(12*q>sum);
 close(a.report().debited*T.cmol/T.alpha,12*q);
 const on=experiment({tonicHz:2,trials:1,dat:1},null,{exchangeFactory:f}),off=experiment({tonicHz:2,trials:1,dat:0},null,{exchangeFactory:f});
 const m=r=>r.exchange.trials[0];
 close(off.perATP*m(off).emitted*L.atpPerDA,off.S,1e-9);
 close(on.perATP*(m(on).emitted*L.atpPerDA+m(on).returned*L.atpPerDAT),on.S,1e-9);
});

test('a store that cannot supply one molecule per site releases nothing and stays untouched',()=>{
 const x=exchangeFactory(base,base)();x.release(1e12);const v=x.report().debited;
 assert.equal(x.release(1,5),0);assert.equal(x.report().debited,v);
});
