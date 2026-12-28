import test from 'node:test';
import assert from 'node:assert/strict';
import {readout,signaling,interactions,S,spineSet,spineOf,spineRef} from './signaling.js';
import {spines} from './spines.js';
import {simulateNigra,nigraGeometry,NIGRA_DUFOUR} from './nigra.js';
import {settled,weightedSpikes,slicePulse,restedEstimates,siteVesicles,STP,quantalSaturable,quinoneRates,quinoneSinks,Q,spikesBetween,geometry,solveTree,workspace,simulate,defaults,reach,fields,K,quantal,train,spikeWindow,MEZA,U,initialState,step,simulateSlow,L,C} from './model.js';
import {simulateDA,simulateMSN} from './electro.js';
import {targets,observe,kAutox,nmFlux} from './calibration.js';
import {calibration} from './calibrationFit.js';
import {readFileSync as readEnergy} from 'node:fs';
import {pyramidal} from '../scripts/energy.mjs';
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
 const a=simulate({}, {frames:false}),more=simulate({load:10},{frames:false}),low=simulate({vmat:.2},{frames:false});
 assert.ok(more.final.b>a.final.b);assert.ok(low.final.b>a.final.b);
 console.log('Endpoint burden: baseline / synthesis 10x / VMAT .2x',a.final.b,more.final.b,low.final.b);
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
test('dopamine neuron model pacemakes, bursts and enters depolarization block',()=>{
 const tonic=simulateDA({duration:10000,warmup:10000}),burst=simulateDA({duration:10000,warmup:10000,protocol:t=>(t%2000)<300?1e-3:0}),block=simulateDA({duration:10000,warmup:10000,protocol:()=>4e-3}),half=simulateDA({duration:10000,warmup:10000,dt:.01});
 const inBurst=burst.spikes.filter(x=>(x*1000%2000)<300).length/1.5;
 console.log('DA neuron Hz: pacemaker / within bursts / 4 µA/cm² / pacemaker at dt/2',tonic.rate,inBurst,block.rate,half.rate);
 assert.ok(tonic.rate>=1&&tonic.rate<=5);
 const high=simulateDA({duration:10000,warmup:10000,protocol:()=>1.5e-3}),two=simulateDA({duration:10000,warmup:10000,protocol:()=>2e-3}),quiet=simulateDA({duration:4000,warmup:10000,protocol:()=>-.2e-3,record:1});
 console.log('DA neuron Hz at 1.5 and 2.0 µA/cm², silenced minimum mV',high.rate,two.rate,quiet.trace.reduce((m,x)=>Math.min(m,x.v),0));
 assert.ok(high.rate>5);assert.ok(two.rate<1);assert.equal(quiet.rate,0);assert.ok(quiet.trace.every(x=>x.v>-90));assert.ok(inBurst>10&&inBurst<30);assert.ok(block.rate<1);assert.ok(Math.abs(half.rate-tonic.rate)<=.2);
});
test('medium spiny neuron model is silent at rest and fires with drive',()=>{
 const rest=simulateMSN({duration:1000,drive:0}),driven=simulateMSN({duration:1000,drive:2});
 assert.equal(rest.rate,0);assert.ok(driven.rate>5&&driven.rate<80);assert.ok(Math.max(...driven.trace.slice(0,5000).map(x=>x.v))>20);
});
test('tonic firing gives nanomolar striatal dopamine and release balances reuptake',()=>{
 const r=simulate({}, {frames:false}),c=r.flux.cycle;console.log('Tonic striatal ECS µM, D1, D2 occupancy',r.final.e,r.final.d1,r.final.d2,'cycle µM/s',c);
 assert.ok(r.final.e>.005&&r.final.e<.05);assert.ok(relative(c.dat+c.ecsLoss,c.release)<.02);assert.ok(r.final.d2>r.final.d1);
 const quiet=simulate({firing:'silent'},{frames:false}),burst=simulate({firing:'burst'},{frames:false});
 assert.ok(quiet.series[40].e<r.series[40].e/10);
 // Settled bursts are followed by long pauses: mean release is not higher than pacemaking, but the peaks are.
 const peak=w=>w.ecs.reduce((m,x)=>Math.max(m,x.e),0),pb=peak(spikeWindow({...defaults,firing:'burst'})),pt=peak(spikeWindow(defaults));
 console.log('Mean release µM/s tonic / burst, peak ECS µM tonic / burst',c.release,burst.flux.cycle.release,pt,pb);assert.ok(pb>2*pt);assert.ok(burst.flux.cycle.release>0);
});
test('quantal kernel conserves molecules without uptake and uses D* = D/λ²',()=>{
 assert.ok(Math.abs(K.Dfree/K.lambdaStr**2-322)<1);
 let total=0;const dr=.05,t=.002;for(let r=dr/2;r<60;r+=dr)total+=quantal(r,t,'str',0)*Math.exp(K.kNs*t)*4*Math.PI*r*r*dr;
 assert.ok(relative(total*602.2*K.alphaStr,K.q)<1e-3);
 const w=spikeWindow({...defaults,firing:'burst'});assert.ok(w.ecs.reduce((m,x)=>Math.max(m,x.e),0)>w.ecs[0].e);assert.ok(train().rate>0);
 const still=spikeWindow({...defaults,release:0,dat:0},K.vref,.08);assert.ok(Math.abs(still.ecs[0].e-.08)<1e-3);assert.ok(still.ecs.at(-1).e>.077&&still.ecs.at(-1).e<.08);
});

test('silenced mode ignores the stored injected current',()=>{
 for(const drive of [-.5,0,.5,2.5]){const quiet=train('silent',drive);assert.equal(quiet.rate,0);}
});
test('onset spikes of depolarization block are not replayed',()=>{
 const blocked=train('tonic',2.5),tonic=train();
 assert.ok(spikesBetween(blocked,0,20)>0);assert.equal(spikesBetween(blocked,20,300),0);assert.equal(blocked.rate,0);
 assert.ok(Math.abs(spikesBetween(tonic,0,300)/300-tonic.rate)<.05);assert.ok(Math.abs(spikesBetween(tonic,-300,0)/300-tonic.rate)<.05);
 assert.equal(spikesBetween(tonic,-7,13),spikesBetween(tonic,-7,0)+spikesBetween(tonic,0,13));
});
test('repeating the settled spike pattern adds no interval that the membrane model does not produce',()=>{
 for(const drive of [0,1.5]){const tr=train('tonic',drive),own=[...tr.spikes,tr.period+tr.spikes[0]].slice(1).map((x,i)=>x-tr.spikes[i]),times=[];
  for(let t=tr.start-.0005;t<300;t+=.001)if(spikesBetween(tr,t,t+.001))times.push(t);
  const gaps=times.slice(1).map((x,i)=>x-times[i]);assert.ok(Math.max(...gaps)<Math.max(...own)+.01);assert.ok(Math.min(...gaps)>Math.min(...own)-.01);}
});
test('spine signaling: dopamine timing sets the sign of plasticity in D1 and D2 neurons',()=>{
 const run=(type,firing,o={})=>signaling({type,input:'pair',train:train(firing,0),rest:train(),p:{...defaults,firing},record:1,...o});
 const d1b=run('d1','burst'),d1t=run('d1','tonic'),d1s=run('d1','silent'),d2t=run('d2','tonic'),d2s=run('d2','silent'),idle=run('d1','burst',{input:'none'}),late=run('d1','burst',{delay:-.3});
 console.log('Synaptic weight after pairing: D1 burst / tonic / silent, D2 tonic / silent, D1 burst before pairing',d1b.weight,d1t.weight,d1s.weight,d2t.weight,d2s.weight,late.weight);
 assert.equal(d1b.outcome,'LTP');assert.equal(d1t.outcome,'LTD');assert.equal(d1s.outcome,'LTD');assert.equal(d2t.outcome,'LTD');assert.equal(d2s.outcome,'LTP');assert.equal(late.outcome,'LTD');
 assert.ok(Math.abs(idle.weight-1)<.01);
 // Firing alone, without cortical input, leaves the weight where it was; so does a challenge that has already ended.
 for(const t of ['d1','d2'])for(const f of ['tonic','burst','silent'])assert.equal(run(t,f,{input:'none'}).outcome,'No lasting change');
 assert.equal(signaling({type:'d1',input:'pair',train:train('burst',0),rest:train(),p:{...defaults,firing:'burst',duration:5},record:1}).outcome,d1t.outcome);assert.ok(d2t.pre<1&&d1t.pre===1);
 // LTP needs PP1 shut off by pThr34-DARPP-32 so that CaMKII stays phosphorylated between trains.
 const min=(r,k)=>r.rows.reduce((m,x)=>Math.min(m,x[k]),1),last=(r,k)=>r.rows.filter(x=>x.t>95&&x.t<99).reduce((m,x)=>Math.max(m,x[k]),0);
 assert.ok(min(d1b,'pp1')<.2&&min(d1s,'pp1')>.8);assert.ok(last(d1b,'ckp')>5*last(d1s,'ckp'));
 for(const r of [d1b,d2s,d1s])for(const x of r.rows)for(const k of ['ca','camp','pka','p34','pp1','ck','ckp','s831','s845','w'])assert.ok(Number.isFinite(x[k])&&x[k]>=0);
 assert.ok(d1b.peak.p34<=S.d32&&d1b.peak.act<=1);assert.ok(interactions.every(e=>e.length===5));
 // Challenge settings do not act before the challenge: silenced firing with reuptake off still starts from pacemaker dopamine.
 const off=signaling({type:'d1',input:'pair',train:train('silent',0),rest:train(),p:{...defaults,firing:'silent',dat:0},record:1});
 assert.ok(off.rows[0].da<.2);assert.equal(off.outcome,'LTD');
});
test('spine geometry: measured necks and heads change the calcium transient and the plasticity outcome',()=>{
 for(const k of ['microns','h01']){const set=spineSet(k);assert.ok(set.length>400);
  for(const s of set)for(const key of ['L','dMean','dMin','dHead','vol','decay','escape','tau','gain','rNeck'])assert.ok(Number.isFinite(s[key])&&s[key]>0);
  for(const s of set){assert.ok(s.dMin<=s.dMean&&s.escape<1&&s.tort>=1);assert.ok(Math.abs(s.vol-Math.PI*Math.pow(s.dHead/1000,3)/6)<1e-12);}
  for(let i=1;i<set.length;i++)assert.ok(set[i].gain*set[i].tau>=set[i-1].gain*set[i-1].tau);}
 // The reference spine reproduces the well-mixed pool exactly.
 const run=(o={})=>signaling({type:'d1',input:'pair',train:train('burst',0),rest:train(),p:{...defaults,firing:'burst'},record:1,...o});
 const pool=run(),ref=run({spine:{tau:S.tauCa,gain:1}});assert.equal(ref.weight,pool.weight);assert.equal(ref.peak.ca,pool.peak.ca);
 // With entry proportional to head volume only the decay time differs between spines.
 assert.ok(spineSet('microns',0).every(s=>s.gain===1));assert.ok(Math.abs(spineOf(spines.microns[0],1/3).gain**3-spineOf(spines.microns[0],1).gain)<1e-9);
 // A larger Ca²⁺ dose gives a higher peak; the median mouse spine keeps dopamine-gated LTP, the largest heads see too little Ca²⁺ to change, the smallest potentiate.
 const set=spineSet('microns'),at=q=>set[Math.round(q*(set.length-1))],lo=run({spine:at(0)}),mid=run({spine:at(.5)}),hi=run({spine:at(1)});
 console.log('D1 burst pairing weight in the mouse spine with the smallest, median and largest Ca²⁺ dose',lo.weight,mid.weight,hi.weight,'peak Ca²⁺ µM',lo.peak.ca,mid.peak.ca,hi.peak.ca);
 assert.ok(lo.peak.ca<mid.peak.ca&&mid.peak.ca<hi.peak.ca);assert.equal(lo.outcome,'No lasting change');assert.equal(mid.outcome,'LTP');assert.equal(hi.outcome,'LTP');
 assert.equal(signaling({type:'d1',input:'pair',train:train('tonic',0),rest:train(),p:defaults,record:1,spine:at(.5)}).outcome,'LTD');
 assert.equal(spineRef.decay,[...spines.microns.map(r=>r[6])].sort((a,b)=>a-b)[262]);
});
test('quinone fate reproduces the da-detox-qc network at pH 7.4 and follows pH',()=>{
 // Branching at pH 7.4 with 2 mM GSH from results/network.json of da-detox-qc: GSH 0.664724, Cys 0.024927, protein Cys 0.03281, protein Lys 0.000558, ascorbate 0.276968, t½ 5.758e-5 s.
 const k=quinoneRates(7.4),r={gsh:k.gsh*2000,cys:k.cys*Q.pool.cys,protCys:k.protCys*Q.pool.protCys,protLys:k.protLys*Q.pool.protLys,asc:k.asc*Q.pool.asc,cyc:k.cyc},t=Object.values(r).reduce((a,b)=>a+b,0);
 for(const [n,x] of Object.entries({gsh:.664724,cys:.024927,protCys:.03281,protLys:.000558,asc:.276968}))assert.ok(Math.abs(r[n]/t-x)<2e-6,n);
 assert.ok(relative(Math.log(2)/t,5.758173564055233e-5)<1e-3);assert.ok(Math.abs(k.cyc-.15)<1e-12&&Math.abs(k.cys-6)<1e-12);
 // Acid slows thiol capture, adduction and cyclization far more than ascorbate reduction.
 const acid=quinoneSinks({...defaults,ph:5.6},2000),ref=quinoneSinks(defaults,2000);
 assert.ok(acid.qp<.1*ref.qp&&acid.qg<.1*ref.qg&&acid.qc<.02*ref.qc&&acid.qa>.9*ref.qa);
 // Every oxidized dopamine is accounted for by one of the five quinone routes.
 const run=simulate({load:3,vmat:.3},{frames:false}),f=run.flux;assert.ok(relative(f.qGSH+f.qCys+f.qAscorbate+f.qAdduct+f.cyclization,f.oxidation)<1e-3);
 assert.ok(relative(f.qAdduct/f.oxidation,.033368)<.02);
 const a=simulate({ph:5.6},{frames:false}),b=simulate({},{frames:false}),none=simulate({gsh:0,asc:0},{frames:false});
 console.log('Quinone adducts after 5 min: pH 7.4 / pH 5.6 / no GSH and no ascorbate',b.final.bq,a.final.bq,none.final.bq);
 assert.ok(a.final.bq<.2*b.final.bq);assert.ok(none.final.bq>5*b.final.bq);
});
test('multi-compartment SNc neuron: geometry, pacemaking, propagation, bursts, silencing and coupling to release',()=>{
 const G=nigraGeometry();assert.equal(G.n,150);assert.ok(G.sections.every((x,i)=>x.parent<i&&x.cap>0&&(!i||x.link>0)));assert.equal(G.sections[G.sections[G.ais].parent].branch,57);
 assert.ok(relative(G.cap,171.018)<1e-4);
 // Reference spike times (ms) of the distal axon from nigra.js of sampledopamineneuron, no current, from rest.
 const r=simulateNigra({duration:1000,warmup:0,record:1});assert.ok(r.spikes.length>=3&&r.soma.length===r.spikes.length);
 assert.ok(r.trace.every(x=>Number.isFinite(x.v)&&Number.isFinite(x.va)&&Number.isFinite(x.vd)&&x.ca>=0));
 assert.ok(Math.max(...r.trace.map(x=>x.va))>20&&Math.max(...r.trace.map(x=>x.vd))>0,'spikes reach the axon and invade the distal dendrite');
 const tonic=train('tonic',0,'multi'),burst=train('burst',0,'multi'),quiet=train('silent',0,'multi'),strong=train('tonic',2.5,'multi');
 console.log('Multi-compartment rates (Hz): tonic / burst mean / 2.5 uA/cm2',tonic.rate,burst.rate,strong.rate);
 assert.ok(tonic.rate>3&&tonic.rate<5);assert.equal(quiet.rate,0);assert.ok(burst.rate>tonic.rate);assert.ok(strong.rate>30,'no depolarization block in this model');
 // D2-autoreceptor feedback slows the pacemaker.
 assert.ok(simulateNigra({duration:3000,d2:0}).rate>1.5*simulateNigra({duration:3000}).rate);
 // The one-compartment default is unchanged and the membrane model changes release, not chemistry constants.
 assert.ok(relative(train().rate,2.1557345773359)<1e-9);
 const a=simulate({membrane:'multi'},{frames:false}),b=simulate({},{frames:false});assert.ok(a.final.e>b.final.e);assert.ok(relative(a.firing.rate,tonic.rate)<1e-12);
 const w=spikeWindow({...defaults,membrane:'multi'});assert.ok(w.lag!==null&&Math.abs(w.lag)<5);assert.equal(spikeWindow(defaults).lag,undefined);
});
test('extended redox mechanisms: off is identical, binding, partition, conservation, slow solver and adaptation',async()=>{
 const {freeIron,partitionFactor,phaseFactors,enzymeExtent,peroxideKernel,R,redoxDefaults}=await import('./redox.js'),{simulateSlow}=await import('./model.js');
 const base=simulate({}, {frames:false});assert.ok(relative(base.final.b,0.0647311)<1e-5);assert.equal(redoxDefaults.extended,0);
 // finite binding-site equilibrium: mass action holds, more sites bind more iron, no sites leaves all iron free
 const f=freeIron(1,5),bound=1-f;assert.ok(relative(f*(5-bound)/bound,R.ironKd)<1e-9);assert.equal(freeIron(1,0),1);assert.ok(freeIron(1,10)<f&&freeIron(5,5)>f);assert.ok(freeIron(1e-9,1e6)>=0);
 assert.equal(partitionFactor(0,10,5),1);assert.equal(partitionFactor(.1,1,5),1);assert.ok(partitionFactor(.05,10,5)>1&&partitionFactor(.05,10,.2)<1);
 assert.equal(phaseFactors(100,{condensate:0,partition:10}).protein,1);
 assert.ok(enzymeExtent(2,.01,5,1e6)<=.01&&enzymeExtent(2,.01,0,1)===0);
 // unit impulse integrates to exp(-kt)
 let m=0;for(let r=.5;r<2000;r+=1)m+=4*Math.PI*r*r*peroxideKernel(r,1);assert.ok(relative(m,Math.exp(-Math.log(2)/R.hHalfLife))<1e-3);
 const hard=simulate({extended:1,load:6,vmat:0,leak:8,gsh:0,regen:0,prx:0,gpx:0,cat:0,energy:0,iron:5,enzyme:5,syn:5,crowding:5,partition:30,mitoROS:5,mitophagy:0,nm:0,duration:60,recovery:0});
 for(const frame of hard.frames)for(const [key,a] of Object.entries(frame))for(const x of a)assert.ok(Number.isFinite(x)&&x>=0,`${key}: ${x}`);
 const last=hard.frames.at(-1);for(let i=0;i<hard.geom.n;i+=37)assert.ok(relative(last.synMon[i]+last.synDrop[i]+last.synOlig[i]+last.synFibril[i],R.synPool*5)<1e-5);
 assert.ok(simulate({extended:1,enzyme:5,duration:60,recovery:0},{frames:false}).flux.enzymeOx>0);
 const stress={load:3,vmat:.3,syn:2,crowding:2},on=simulateSlow({...stress,nrf2:1},{hours:6}),off=simulateSlow({...stress,nrf2:0},{hours:6}),half=simulateSlow({...stress,nrf2:1},{hours:6},{dt:2.5});
 assert.equal(off.final.defense,0);assert.ok(on.final.defense>0&&on.final.h<off.final.h&&on.final.bh<off.final.bh);assert.ok(on.final.mito<1&&on.final.synDrop>0&&on.final.synOlig>0);
 assert.ok(relative(on.final.b,half.final.b)<.02);
 const nm0=simulateSlow({nm:0},{hours:1}),nm2=simulateSlow({nm:2},{hours:1});assert.ok(nm2.final.ironSoma<nm0.final.ironSoma&&nm2.final.soma<nm0.final.soma);
 assert.throws(()=>simulateSlow({}, {hours:500}));assert.throws(()=>simulateSlow({}, {hours:24,schedule:'x'}));
 const pre=simulateSlow(stress,{hours:24,schedule:'precondition'}),pulse=simulateSlow(stress,{hours:24,schedule:'pulse'});
 console.log('Slow 6 h damage NRF2 on/off',on.final.b,off.final.b,'24 h precondition/pulse',pre.final.b,pulse.final.b,'dt error',relative(on.final.b,half.final.b));
});
test('unified cell and two-pool vesicles: mapping, local profiles, resting equivalence, gradient and directions',()=>{
 const G=geometry(2,MEZA),E=nigraGeometry(),o={frames:false};
 assert.ok(G.sec&&G.sec[0]===0&&G.nodes.every((x,i)=>i===0||x.parent<i));
 // Every electrical compartment owns chemistry nodes, and the mapped volume equals the electrical volume.
 const vol=new Float64Array(E.n);for(let i=0;i<G.real;i++){assert.ok(G.sec[i]>=0&&G.sec[i]<E.n);vol[G.sec[i]]+=G.volume[i];}
 for(let i=G.real;i<G.n;i++)assert.equal(G.sec[i],-1);
 assert.ok(vol.every(x=>x>0));assert.ok(relative(vol.reduce((a,b)=>a+b,0),E.sections.reduce((a,b)=>a+b.volume,0))<.02);
 assert.ok(G.nodes.slice(1).every(x=>x.len<=4+1e-9),'no chemistry volume longer than 2·dx');
 assert.equal(geometry(2).sec,null);
 // Per-compartment profile sums to the whole-cell ATP estimate; requesting it does not change the spikes.
 const pr=simulateNigra({duration:2000,profile:true}),plain=simulateNigra({duration:2000});
 assert.deepEqual(pr.spikes,plain.spikes);
 const total=pr.profile.atp.reduce((a,x,i)=>a+x*E.sections[i].volume,0)/E.sections.reduce((a,b)=>a+b.volume,0);
 assert.ok(relative(total,pr.atp)<.02,`profile ${total} vs whole cell ${pr.atp}`);
 assert.ok(pr.profile.ca.every(x=>x>=0)&&pr.profile.rate.every(x=>x>=0));
 // Unified cell: local load follows firing.
 const u={neuron:MEZA,membrane:'multi'},rest=simulate(u),fast=simulate({...u,drive:2.5}),nofb=simulate({...u,drive:2.5,caMito:0},o);
 const k=rest.series.findLastIndex(x=>x.t<defaults.duration),at=(r,f,i=0)=>r.frames[k][f][i];
 assert.ok(relative(at(rest,'ca'),1)<1e-6&&at(fast,'ca')>2,'somatic Ca2+ load rises with firing');
 assert.ok(at(fast,'pump')>2*at(rest,'pump')&&at(fast,'atp')<at(rest,'atp')-.05);
 assert.ok(at(rest,'atp')>.75&&at(rest,'atp')<.9,'resting pacemaking uses about a fifth of the assumed capacity');
 assert.ok(at(fast,'h')>at(rest,'h'));assert.ok(fast.final.soma>nofb.final.soma&&nofb.final.soma>rest.final.soma);
 assert.equal(at(rest,'pump',G.n-1),0);
 console.log('Unified cell soma, rest vs 2.5 uA/cm2: ATP fraction',at(rest,'atp'),at(fast,'atp'),'Ca ratio',at(fast,'ca'),'pump uM/s',at(rest,'pump'),at(fast,'pump'));
 // With the other reconstructions or the one-compartment membrane nothing is coupled.
 const c=simulate({neuron:MEZA},o);assert.ok(relative(c.final.c,simulate({},o).final.c)<.01);
 // Two-pool vesicles start at the one-pool state and stay near it.
 const one=simulate({},o),two=simulate({vesicle:'two'},o);
 // The one-pool reference drifts by about 2% over the run; the capacity term holds the two-pool store closer to its starting value.
 for(const f of ['c','v'])assert.ok(relative(two.series[5][f],one.series[5][f])<.03&&relative(two.final[f],one.final[f])<.1,`${f}: ${two.final[f]} vs ${one.final[f]}`);
 assert.ok(relative(two.final.b,one.final.b)<.1&&relative(two.final.e,one.final.e)<.05);
 assert.ok(relative(two.final.grad,U.grad0)<.01&&relative(two.final.vr,U.ready*two.final.v)<.02);
 // Collapsing the gradient empties the store; slow refill depletes the releasable pool and lowers extracellular dopamine.
 const off=simulate({vesicle:'two',vatpase:0},o);assert.ok(off.final.grad<1e-3&&off.final.v<.05*two.final.v&&off.final.c>2*two.final.c&&off.final.b>two.final.b);
 const slow=simulate({vesicle:'two',refill:.2},o);assert.ok(slow.final.vr<.8*two.final.vr&&slow.final.e<two.final.e);
 const low=simulate({vesicle:'two',vmat:.2},o);assert.ok(low.final.c>two.final.c&&low.final.v<two.final.v&&low.final.b<simulate({vmat:.2},o).final.b,'a partly empty store loads faster than in the one-pool model');
 for(const r of [off,slow,low,fast])for(const m of r.series)for(const x of Object.values(m))assert.ok(Number.isFinite(x)&&x>=0);
 console.log('Two-pool damage ratio to reference: VMAT2 0.2x',low.final.b/two.final.b,'(one pool',simulate({vmat:.2},o).final.b/one.final.b,') V-ATPase off',off.final.b/two.final.b);
});

test('two-pool leakage and release exactly account for the change in stored dopamine',()=>{
 const geom=geometry(8),p={...defaults,vesicle:'two',release:3,leak:8};
 for(const dt of [.25,5]){
  const s=initialState(geom,.25,p),w=workspace(geom.n),before=s.v.slice();
  step(geom,s,p,dt,0,w,null,true);
  assert.ok(w.rel.some(x=>x>0));
  for(let i=0;i<geom.n;i++)assert.ok(Math.abs(before[i]+dt*w.vm[i]-s.v[i]-dt*(w.leak[i]+w.rel[i]))<1e-10,'store loss must reach either cytosol or extracellular pool');
 }
});
test('proton gradient is stable at the 5 s step of the hours-to-days solver',()=>{
 const q={vesicle:'two',vatpase:.05,vmat:3},coarse=simulateSlow(q,{hours:1},{dt:5}),fine=simulateSlow(q,{hours:1},{dt:.25}),tail=coarse.series.slice(-50).map(x=>x.grad);
 assert.ok(Math.min(...tail)>.9*Math.max(...tail),'no alternation between zero and a finite gradient');
 assert.ok(relative(coarse.final.grad,fine.final.grad)<.02&&relative(coarse.final.b,fine.final.b)<.05);
});

test('stoichiometric ledger: off is identical, dopamine and glutathione mass balance, ATP prices and catalytic NQO1',()=>{
 const o={frames:false},off=simulate({},o),on=simulate({ledger:1},o);
 assert.equal(off.final.gssg,0);assert.equal(off.final.gsx,0);assert.equal(off.flux.atpVmat,0);
 // Step-level balances under heavy stress, with every sink active.
 const geom=geometry(8),p={...defaults,ledger:1,load:10,vmat:.3,nqoQ:.5,firing:'burst',gsh:.5},s=initialState(geom,.25,p),w=workspace(geom.n),dt=.25,alpha=[K.alphaSnc,K.alphaStr];
 for(let i=0;i<geom.n;i++)s.g[i]*=p.gsh;
 const sum=f=>{let a=0;for(let i=0;i<geom.n;i++)a+=geom.volume[i]*f(i);return a;};
 const da=()=>sum(i=>s.c[i]+s.v[i])+alpha[0]*geom.zoneVol[0]*s.ez[0]+alpha[1]*geom.zoneVol[1]*s.ez[1],thiol=()=>sum(i=>s.g[i]+2*s.gssg[i]+s.gsx[i]);
 let worstDA=0,worstG=0;
 for(let j=0;j<400;j++){
  const d0=da(),g0=thiol(),e0=[s.ez[0],s.ez[1]];step(geom,s,p,dt,j*dt,w);
  const net=dt*sum(i=>w.synth[i]-w.ma[i]-w.ox[i]-w.enzyme[i]+w.qa[i]+w.qn[i])-dt*K.kNs*(alpha[0]*geom.zoneVol[0]*s.ez[0]+alpha[1]*geom.zoneVol[1]*s.ez[1]);
  worstDA=Math.max(worstDA,Math.abs(da()-d0-net)/d0);worstG=Math.max(worstG,Math.abs(thiol()-g0-dt*sum(i=>w.gs[i]))/g0);
 }
 assert.ok(worstDA<1e-9,'dopamine: '+worstDA);assert.ok(worstG<1e-9,'glutathione: '+worstG);
 assert.ok(s.gssg.every(x=>x>=0)&&s.g.every(x=>x>=0)&&s.atp.every(x=>x>0&&x<=1));
 // ATP: loading is priced, so more VMAT2 costs ATP even with damage disabled; firing and extra expression cost ATP too.
 const clean=simulate({ledger:1,adduction:0},o),more=simulate({ledger:1,adduction:0,vmat:2},o);
 assert.ok(more.final.atp<clean.final.atp-.005&&more.final.b===0);
 assert.ok(relative(on.flux.atpVmat,L.atpPerDA*(1+L.hLeak)*on.flux.vmat)<.05&&relative(on.flux.atpGsh,2*on.flux.gshSynth)<1e-9);
 const burst=simulate({ledger:1,firing:'burst'},o),low=r=>Math.min(...r.series.map(x=>x.atp));
 // The one-compartment burst protocol has a lower mean rate than pacemaking, so only its nadir is deeper; steady faster firing costs more in total.
 const fast=simulate({ledger:1,drive:1},o);
 assert.ok(low(burst)<low(on)&&fast.flux.atpCa>on.flux.atpCa&&low(fast)<low(on));
 assert.ok(simulate({ledger:1,aldh:3},o).flux.atpMaint>0&&on.flux.atpMaint===0);
 // Thiols: conjugation is a permanent loss that only capped synthesis replaces; NQO1 on the quinone spends NADPH, not GSH.
 const q={ledger:1,load:10,vmat:.3},stress=simulate(q,o),capped=simulate({...q,jcys:0},o),nqo=simulate({...q,nqoQ:1},o);
 assert.ok(stress.final.gsx>3*on.final.gsx&&capped.flux.gshSynth===0&&capped.final.g<stress.final.g);
 assert.ok(nqo.flux.qNQO1>0&&nqo.flux.gshExport<.8*stress.flux.gshExport&&nqo.final.bq<stress.final.bq&&nqo.final.nad<stress.final.nad);
 assert.ok(reach({...defaults,ledger:1,nqoQ:2})[0].L<reach(defaults)[0].L);
 const dead=simulate({ledger:1,vesicle:'two',vatpase:0,duration:300,recovery:0},o),live=simulate({ledger:1,vesicle:'two',duration:300,recovery:0},o);
 assert.ok(dead.flux.atpVmat<1e-9&&live.flux.atpVmat>1,'two-pool vesicle ATP is what the V-ATPase pumps: none with the pump off');
 const slow=simulateSlow({...q,jcys:.2},{hours:6});
 assert.ok(slow.final.g<slow.series[0].g&&slow.series.every(m=>Object.values(m).every(Number.isFinite)));
});

test('3-D tissue: hybrid near field matches free diffusion, conserves mass, and beats single-voxel deposition; DAT sweep and specificity bookkeeping',async()=>{
 const {trial,near,quantum,T,experiment,screening,radius,information,erfc}=await import('./tissue.js');
 const a=quantum(),free={uptake:0,warm:0,window:.02},o={single:1,empty:1,cloud:0,every:1};
 assert.ok(Math.abs(a-79.07)<.01&&Math.abs(erfc(.5)-.4795)<1e-4);
 const h=trial(free,o),v=trial({...free,hybrid:0},o);
 assert.ok(Math.abs(h.mass/a-1)<1e-9&&Math.abs(v.mass/a-1)<1e-9);
 // Peaks next to the site are exact in the hybrid and several-fold too low when the quantum is put into one voxel.
 for(const [i,r] of [[0,.2],[1,.5],[2,1]]){const exact=near(a,r,r*r/6/T.D);assert.ok(Math.abs(h.probes[i].peak/exact-1)<1e-6);assert.ok(v.probes[i].peak<.5*exact);}
 // After the handoff the grid stays within 15% of the analytic solution inside 2 µm.
 for(const row of h.trace.filter(x=>x.t>h.handoff+1e-9))for(const [k,r] of [['T0.2',.2],['T0.5',.5],['T1',1],['OT2',2]])assert.ok(Math.abs(row[k]/near(a,r,row.t)-1)<.15,`${k} at ${row.t}`);
 // Tonic level follows release = saturable uptake, and stronger DAT lowers it and shortens the screening length.
 const lo=trial({dat:.5,cloud:0}),hi=trial({dat:2,cloud:0}),one=trial({});
 assert.ok(one.p50>.5*one.c0&&one.p50<2*one.c0&&lo.c0>one.c0&&one.c0>hi.c0&&screening(.5)>screening(2)&&Math.abs(screening()-3.712)<.01);
 assert.ok(one.p995>3*one.p50&&radius(T.kd1)>1&&radius(T.kd1)<2&&radius(T.kd2)>radius(T.kd1));
 assert.deepEqual(trial({}).probes,one.probes);
 const e=experiment({trials:4});
 assert.ok(Number.isFinite(e.S)&&e.da>0&&Math.abs(e.atp/e.da-(.8+2/3))<1e-12&&e.hitFraction>=0&&e.info>=0&&e.info<=1);
 assert.ok(information([1,2,3,4],[5,6,7,8])>.5&&information([1,5,2,6],[1,5,2,6])===0&&information([0,0,0],[0,0,0])===0);
 // A burst later than the default window is still simulated; with no tonic firing the pre-burst level is zero and hits equal releases.
 const late=trial({tonicHz:0,burstN:10,delay:2}),lateE=experiment({trials:4,tonicHz:0,burstN:10,delay:2});
 assert.ok(late.released>0&&late.slice&&late.p50===0&&lateE.tonic===0&&Number.isNaN(lateE.ratio)&&lateE.da>0&&lateE.dwT[0]>0);
 assert.equal(trial({tonicHz:0,burstN:10,delay:2,sync:0}).hit,0);
 // Link to the neuron: the reference maps to itself; low VMAT2 lowers what a terminal can release and raises damage; release probability scales release.
 const {fromNeuron}=await import('./tissue.js'),nb=simulate({duration:120,recovery:0},{frames:false}),nl=simulate({duration:120,recovery:0,vmat:.3},{frames:false}),same=fromNeuron(nb,nb),low=fromNeuron(nl,nb);
 assert.ok(same.fill===1&&same.damageRatio===1&&same.rel===1&&same.tonicHz>0&&Number.isNaN(same.atpRatio)&&low.fill<.9&&low.damageRatio>1);
 // The handoff reads the end of the challenge whatever the recovery, and only the releasable pool with two-pool vesicles.
 const nr=simulate({duration:120,recovery:600,vmat:.3},{frames:false});assert.ok(Math.abs(fromNeuron(nr,nb).fill-low.fill)<.03);
 const tb=simulate({duration:120,recovery:0,vesicle:'two'},{frames:false}),t0=fromNeuron(simulate({duration:120,recovery:0,vesicle:'two',refill:0},{frames:false}),tb);assert.ok(t0.pool==='releasable'&&t0.fill<.5);
 assert.ok(trial({dat:.01,rel:3,cloud:0}).c0>=trial({dat:.5,rel:3,cloud:0}).c0);
 assert.ok(trial({rel:2,cloud:0}).released>1.5*trial({cloud:0}).released&&trial({rel:0,cloud:0}).released===0);
 // Common random numbers: a later burst keeps the same pre-tag tonic releases, so the pre-burst trace is identical.
 const early=trial({delay:.1,cloud:0}),later=trial({delay:2,cloud:0});
 assert.deepEqual(later.trace.filter(r=>r.t<.3),early.trace.filter(r=>r.t<.3));
 // A longer glutamate-to-burst delay leaves less eligibility for the same dopamine.
 assert.ok(experiment({trials:4,delay:1}).dwT[0]<e.dwT[0]);
});

test('postsynaptic readout: kinase contrast and AMPA left 10 and 30 min after the protocol',()=>{
 const args=f=>({type:'d1',input:'pair',train:train(f,0),rest:train(),p:{...defaults,firing:f}}),b=readout(args('burst')),t=readout(args('tonic'));
 console.log('D1 burst pairing: PKA and CaMKII contrast vs pacemaker',b.contrast.pkaFiring,b.contrast.ckFiring,'AMPA end / 10 min / 30 min',b.test.end,b.test.at[0].post,b.test.at[1].post,'pacemaker pairing',t.test.end,t.test.at[0].post,t.test.at[1].post);
 // Burst pairing raises both kinases over pacemaker pairing and leaves AMPA above baseline after the decay window; it never falls below baseline.
 assert.ok(b.contrast.pkaFiring>1.5&&b.contrast.ckFiring>1.5);assert.ok(Math.abs(t.contrast.pkaFiring-1)<1e-9);
 assert.ok(b.test.end>b.test.at[0].post&&b.test.at[0].post>b.test.at[1].post&&b.test.at[1].post>1.1);assert.ok(b.test.after.every(x=>x.post>=1&&x.stable>=1&&x.stable<=x.post+1e-9));
 assert.ok(b.test.retained[1]>0&&b.test.retained[1]<1);
 // The labile part goes: 30 min later the weight is within 2% of its stable part, and a weakly tagged depression has mostly decayed.
 assert.ok(Math.abs(b.test.at[1].post-b.test.at[1].stable)<.02);assert.ok(t.test.end<.9&&t.test.at[1].post>.95);
 // No cortical input: nothing induced, nothing left.
 assert.ok(Math.abs(b.noGlu.end-1)<.01&&Math.abs(b.noGlu.at[1].post-1)<.01);
 // Means are over every step: 1 Hz spikes alone leave CaMKII almost inactive on average, and a challenge shorter than the protocol ends the bursts with it.
 const post=readout({...args('burst'),input:'post'});assert.ok(post.test.ckMean<.02,`${post.test.ckMean}`);
 const short=readout({...args('burst'),p:{...defaults,firing:'burst',duration:5}});assert.ok(Math.abs(short.contrast.pkaFiring-1)<.2&&short.test.end<1);
 // The layer is optional: the default call is unchanged and has no tail.
 const plain=signaling({...args('burst'),record:1});assert.equal(plain.after.length,0);assert.equal(plain.end.stable,1);
});

test('P187S sweep analysis: divergence boundary and stressor ratios',async()=>{
 const {boundary,manifold}=await import('./p187s.js');
 // Ratio 1.2 at f = .1 and 1.0 at f = 1: the 10% crossing is halfway in log f.
 const b=boundary([{f:.1,ratio:1.2},{f:1,ratio:1}]);assert.ok(Math.abs(b.f-Math.sqrt(.1))<1e-9);
 const none=boundary([{f:.02,ratio:1.04},{f:1,ratio:1}]);assert.ok(none.below&&Math.abs(none.max-1.04)<1e-12);
 const run=(combo,f,b)=>({combo,q:1,f,final:{all:{b}}}),data={fractions:[.1,1],runs:[run([],.1,3),run([],1,2),run(['gsh'],.1,8),run(['gsh'],1,4)]};
 const m=manifold(data,{q:1});assert.equal(m.length,2);assert.equal(m[1].stress,2);assert.equal(m[1].points[0].ratio,2);assert.ok(m[0].boundary.f>.1&&m[0].boundary.f<1);
});
test('P187S calibrated sweep: same grid as the default sweep; mutant shows in quinone adducts, not total damage',async()=>{
 const {readFileSync}=await import('node:fs'),{manifold}=await import('./p187s.js'),{params}=await import('../scripts/p187s-sweep.mjs');
 const load=f=>JSON.parse(readFileSync(new URL(f,import.meta.url))),base=load('./p187s.json'),cal=load('./p187s-cal.json'),id=r=>[r.slow?1:0,r.combo.join(),r.q,r.f].join('|');
 assert.equal(cal.calibrated,1);assert.equal(cal.hours,base.hours);assert.deepEqual(cal.runs.map(id),base.runs.map(id));
 assert.equal(params(.02,1,['gsh']).calibrated,0);const p=params(.02,1,['gsh'],1);assert.ok(p.calibrated===1&&p.gsh===.5&&p.nqo===.02&&p.nqoQ===1);
 for(const r of manifold(cal,{q:1,key:'b'}))for(const pt of r.points)assert.ok(Math.abs(pt.ratio-1)<1e-3,'total damage is unchanged by the working fraction');
 for(const r of manifold(cal,{q:1,key:'bq'}))assert.ok(r.points[0].ratio>1.7&&r.points[0].ratio<2.2);
 const wt=cal.runs.find(r=>!r.slow&&!r.combo.length&&r.q===1&&r.f===1).final.all;assert.ok(wt.bl/wt.b>.99&&wt.bq/wt.b<1e-4);
});
test('P187S live case: wild type and mutant use the sweep settings and differ only in the working fraction',async()=>{
 const {liveCase,params}=await import('./p187s.js'),seen=[];
 const fake=(p,o)=>{seen.push([p,o]);return simulate({...p,duration:20},o);};
 const r=liveCase({f:.05,q:1,combo:['gsh','iron'],calibrated:1,minutes:10},fake);
 assert.equal(seen.length,2);const [[wt],[mu,opt]]=seen;assert.ok(opt.state&&opt.frames===false);
 assert.deepEqual({...mu,nqo:1},wt);assert.deepEqual(wt,{...params(1,1,['gsh','iron'],1),duration:600});assert.equal(mu.nqo,.05);
 for(const k of ['all','soma','bouton'])assert.ok(Number.isFinite(r.wt[k].b)&&Number.isFinite(r.mutant[k].bq));
 assert.ok(r.mutant.all.bq>r.wt.all.bq,'less working NQO1 leaves more quinone adducts at rate 1×');
});
test('DOPAL-to-protein rate: held clearance leaves DOPAL unchanged and the adduct pool scales with the rate',async()=>{
 const {params,regional,rescale,ranges,DOPAL_MAX}=await import('./p187s.js'),{readFileSync}=await import('node:fs');
 const run=(cal,extra)=>{const r=simulate({...params(1,1,[],cal),...extra,duration:60},{frames:false,state:true});return {all:regional(r.geom,r.state).all,l:r.state.l};};
 const base=run(1,{}),same=run(1,{dopalAdduct:1,dopalHold:1});assert.equal(same.all.bl,base.all.bl,'hold is inert at the model rate');
 for(const m of [.01,4]){const x=run(1,{dopalAdduct:m,dopalHold:1});
  assert.ok(Math.abs(x.all.bl/base.all.bl/m-1)<.01,`calibrated pool scales as m at ${m}`);
  for(let i=0;i<x.l.length;i+=37)assert.ok(Math.abs(x.l[i]-base.l[i])<=.05*Math.max(base.l[i],1e-9),'DOPAL level within 5%');
  for(const k of ['bq','bh','g','atp'])assert.ok(Math.abs(x.all[k]-base.all[k])<=1e-5*Math.abs(base.all[k]),k+' unchanged');
  const r=rescale(base.all,m,1);assert.ok(Math.abs(r.b-x.all.b)<.01*x.all.b);}
 const d0=run(0,{}),d4=run(0,{dopalAdduct:4});assert.ok(Math.abs(rescale(d0.all,4,0).bl/d4.all.bl-1)<.01,'default-rate rescale');
 assert.ok(DOPAL_MAX>4&&DOPAL_MAX<5);
 for(const f of ['p187s.json','p187s-cal.json']){const data=JSON.parse(readFileSync(new URL(f,import.meta.url))),rows=ranges(data),one=rows.find(r=>r.m===1),w=data.runs.find(r=>!r.slow&&!r.combo.length&&r.q===1&&r.f===1).final.all;
  assert.ok(Math.abs(one.share.bl-w.bl/w.b)<1e-3,'m = 1 reproduces the stored run');assert.equal(rows[0].share.bl,0);
  for(const r of rows){assert.ok(Math.abs(r.share.bl+r.share.bq+r.share.bh-1)<1e-9);for(const x of r.ratio)assert.ok(x.min<=x.max&&x.min>.99);}
  const check=JSON.parse(readFileSync(new URL('p187s-dopal-check.json',import.meta.url))).runs.filter(r=>!!r.cal===!!data.calibrated);assert.equal(check.length,12);
  for(const r of check){const s=data.runs.find(x=>!x.slow&&x.q===r.q&&x.f===r.f&&x.combo.join()===r.combo.join()).final.all,x=r.final.all;
   assert.ok(Math.abs(rescale(s,r.m,data.calibrated).bl/x.bl-1)<(data.calibrated?.06:1e-3),'rescaled DOPAL pool matches the full run');
   for(const k of ['bq','bh','atp'])assert.ok(Math.abs(s[k]/x[k]-1)<.01,k+' within 1% of the full run');}
  if(data.calibrated)assert.ok(Math.max(...rows.flatMap(r=>r.ratio.map(x=>x.max)))<1.005,'calibrated: mutant stays within 0.5% at every DOPAL rate');}
});
test('calibrated preset reaches its published targets at rest and leaves the default rates alone',()=>{
 const off=observe(simulate({duration:120,recovery:0},{frames:false,state:true})),on=observe(simulate({calibrated:1,duration:120,recovery:0},{frames:false,state:true}));
 // Off by default: the uncalibrated reference state is unchanged.
 assert.equal(defaults.calibrated,0);assert.ok(off.cSoma>1&&off.dopal<.1);
 const t=Object.fromEntries(targets.map(x=>[x.id,x.value]));
 assert.ok(relative(on.cSoma,t.cSoma)<.05,'somatic cytosolic dopamine at the 0.1 µM detection limit');
 assert.ok(relative(on.store,calibration.refStore)<.05,'store kept at reference size');
 assert.ok(relative(on.dopal,t.dopal)<.1,'DOPAL at 3% of dopamine');
 // Autoxidation: 0.24 µM H₂O₂ per hour from 20 µM dopamine.
 assert.ok(relative(.001*C.ox,.24/20/3600)<1e-4&&relative(kAutox*20*3600,.24)<1e-12);
 // Steady: the fitted state does not drift over the run.
 const later=observe(simulate({calibrated:1,duration:600,recovery:0},{frames:false,state:true}));
 for(const k of ['cSoma','store','dopal'])assert.ok(relative(later[k],on[k])<.03,k+' drifts');
 // Oxidation falls by orders of magnitude; the calibrated flux is below what neuromelanin build-up would need.
 assert.ok(on.oxFlux<off.oxFlux/1000&&nmFlux()[0]>on.oxFlux&&nmFlux()[1]>nmFlux()[0]);
 // Check rows use regional fluxes: somatic oxidation is the calibrated constant times somatic cytosolic dopamine.
 assert.ok(relative(on.oxFlux,.001*C.ox*on.cSoma)<.02&&on.conjFlux>0&&relative(on.cysLife[1],10*on.cysLife[0])<1e-12);
 // The diffusion-reach table follows the calibrated ALDH rate.
 const dopal=p=>reach({...defaults,...p}).find(x=>x.name==='DOPAL');
 assert.ok(relative(dopal({calibrated:1}).tau,1/(.4*C.aldh+.001))<1e-12&&dopal({calibrated:1}).tau>50*dopal({}).tau);
});
test('per-run regime diagnostics follow their definitions',async()=>{
 const {diagnostics,diagnosticRow,VAR,regime}=await import('./diagnostics.js'),{screening,T}=await import('./tissue.js');
 const go=q=>{const p={...defaults,...q,duration:30,recovery:10},r=simulate(p,{frames:false});r.electro=spikeWindow(p,r.series[0].v,r.series[0].e);return r;};
 const r=go({}),d=diagnostics(r);
 assert.ok(relative(d.lDAT,Math.sqrt(T.D*T.km/T.vmax))<1e-12&&relative(diagnostics(go({dat:.25})).lDAT,2*d.lDAT)<1e-12);
 const e=r.electro.ecs.map(x=>x.e).sort((a,b)=>a-b);
 assert.ok(d.peakToTonic>1&&relative(d.peakToTonic,e[Math.floor(.995*e.length)]/e[Math.floor(.5*e.length)])<1e-12);
 // Damköhler number = k r² / D, and the length scale is r / √Da.
 assert.ok(relative(d.DaAll,d.kAll*VAR.r**2/d.DQ)<1e-12&&relative(d.reachQ,VAR.r/Math.sqrt(d.DaAll))<1e-12);
 assert.equal(d.DaNqo,0);
 const n=diagnostics(go({ledger:1,nqoQ:1}));
 assert.ok(n.DaNqo>0&&n.DaAll>d.DaAll);
 // Less GSH means slower quinone removal.
 assert.ok(diagnostics(go({gsh:.25})).DaAll<d.DaAll);
 assert.ok(regime(.01).startsWith('well mixed')&&regime(100).startsWith('local')&&regime(NaN)==='not defined');
 // GSH half time: interpolated when crossed, projected from the net loss rate when not, and absent with no net loss.
 const fake=g=>diagnostics({...r,challengeEnd:undefined,series:r.series.map((m,i)=>({...m,g:g(m.t,i)}))});
 const x=fake(t=>100-2*t);
 assert.ok(x.gshCrossed&&relative(x.tauGSH,25)<1e-9);
 const y=fake(t=>100-.1*t);
 assert.ok(!y.gshCrossed&&y.tauGSH===null&&relative(y.tauGSHProjected,500)<1e-9);
 const z=fake(()=>100);
 assert.ok(!z.gshCrossed&&z.tauGSHProjected===Infinity&&diagnosticRow({...r,challengeEnd:undefined,series:r.series.map(m=>({...m,g:100}))}).tauGSHProjected===null);
 assert.ok(d.atpNadir<=d.atpStart&&relative(d.dopalOverQuinone,d.dDopal/d.dQuinone)<1e-12);
 // The challenge-end state does not depend on how long recovery is, and adding the snapshot leaves the series alone.
 const ends=[0,600].map(recovery=>simulate({...defaults,duration:60,recovery,gsh:.25,load:10},{frames:false}));
 assert.equal(ends[0].challengeEnd.t,60);assert.ok(relative(ends[1].challengeEnd.g,ends[0].challengeEnd.g)<1e-12&&relative(diagnostics(ends[1]).tauGSHProjected,diagnostics(ends[0]).tauGSHProjected)<1e-12);
 assert.ok(relative(ends[0].challengeEnd.g,ends[0].series.at(-1).g)<1e-12);
 // Without the snapshot the end state is interpolated to the challenge end.
 assert.ok(relative(fake(t=>100-.1*t).gshRate,.1)<1e-9&&relative(diagnostics({...r,challengeEnd:undefined,series:r.series.map(m=>({...m,g:100-.1*m.t}))}).gshRate,.1)<1e-9);
 // A pool that starts empty has no half time.
 const empty=fake(()=>0);assert.ok(!empty.gshDefined&&!empty.gshCrossed&&empty.tauGSH===null&&Number.isNaN(empty.tauGSHProjected));
 // Extended redox: induced defenses raise the NQO1 route by the solver's gain.
 const ex={...r,params:{...r.params,extended:1,ledger:1,nqoQ:1,nrf2:1},challengeEnd:{...r.challengeEnd,defense:.5,synDrop:0,nad:1}},pl={...ex,params:{...ex.params,extended:0}};
 assert.ok(relative(diagnostics(ex).kNqo,2.5*diagnostics(pl).kNqo)<1e-12);
 // The ATP nadir includes the challenge-end snapshot when it falls between stored samples.
 const low=diagnostics({...r,challengeEnd:{...r.challengeEnd,atp:.1}});assert.ok(low.atpNadir===.1&&low.atpNadirTime===30);
 // Without the spike window the ratio is absent, not an error.
 assert.ok(Number.isNaN(diagnostics({...r,electro:undefined}).peakToTonic));
});

test('Dufour-fitted channel set: slow regular pacemaking, burst, silencing, axon follows soma up to 1 µA/cm²',()=>{
 const tonic=train('tonic',0,'dufour'),burst=train('burst',0,'dufour'),quiet=train('silent',0,'dufour');
 console.log('Dufour-fitted rates (Hz): tonic / burst mean',tonic.rate,burst.rate);
 // Dufour et al. 2014, P21–P23: interspike interval 0.72 ± 0.32 s.
 assert.ok(1/tonic.rate>.4&&1/tonic.rate<1.04);assert.equal(quiet.rate,0);assert.ok(burst.rate>tonic.rate&&burst.rate<12);
 const r=simulateNigra({duration:4000,params:NIGRA_DUFOUR,protocol:()=>1e-3});assert.ok(Math.abs(r.spikes.length-r.soma.length)<=1&&r.rate>tonic.rate);
 assert.ok(simulateNigra({duration:6000,d2:0,params:NIGRA_DUFOUR}).rate>1.5*tonic.rate);
 const a=simulate({membrane:'dufour'},{frames:false});assert.ok(relative(a.firing.rate,tonic.rate)<1e-12&&Number.isFinite(a.final.e));
});

test('damage yields are inert at 1, act on their own route, and the rescaled P187S ranges match full runs',async()=>{
 const {readFileSync}=await import('node:fs'),P=await import('./p187s.js'),{simulate,defaults}=await import('./model.js');
 const run=x=>simulate({...defaults,extended:1,ledger:1,recovery:0,duration:120,...x}).final,a=run({}),b=run({quinoneAdduct:1,peroxideDamage:1}),q=run({quinoneAdduct:10}),h=run({peroxideDamage:10});
 for(const k of Object.keys(a))if(typeof a[k]==='number')assert.equal(a[k],b[k]);
 assert.ok(q.bq>5*a.bq&&q.bq<10*a.bq&&Math.abs(q.bl/a.bl-1)<.05);assert.ok(h.bh>9*a.bh&&h.bh<=10.001*a.bh&&Math.abs(h.bq/a.bq-1)<.01);
 const ck=JSON.parse(readFileSync(new URL('./p187s-yield-check.json',import.meta.url)));assert.equal(ck.runs.length,40);
 for(const cal of [true,false]){const d=JSON.parse(readFileSync(new URL(cal?'./p187s-cal.json':'./p187s.json',import.meta.url))),rs=ck.runs.filter(r=>!!r.cal===cal),est=r=>P.rescaleYields(P.pick(d,{combo:r.combo,q:r.q,f:r.f}),{m:r.m,yq:r.yq,yh:r.yh},cal).b;
  for(const r of rs){assert.ok(Math.abs(est(r)/r.final.all.b-1)<(cal?.02:.14));if(r.f===1)continue;const w=rs.find(x=>x.f===1&&x.m===r.m&&x.yq===r.yq&&x.yh===r.yh&&x.combo.join()===r.combo.join());assert.ok(Math.abs(est(r)/est(w)-r.final.all.b/w.final.all.b)<.02);}
  const base=P.yieldRanges(d,1).find(r=>r.yh===1).cells.find(c=>c.yq===1),old=P.ranges(d).find(r=>r.m===1).ratio;assert.ok(Math.abs(base.max-Math.max(...old.map(x=>x.max)))<1e-9);
  if(cal){assert.ok(Math.max(...P.yieldRanges(d,1).flatMap(r=>r.cells.map(c=>c.max)))<1.001);assert.ok(Math.max(...P.yieldRanges(d,0).flatMap(r=>r.cells.map(c=>c.max)))>1.3);}}
});

test('oxidation upper bound: off by default, needs calibrated rates, scales oxidation by the neuromelanin gap; rescaled P187S ranges match full runs',async()=>{
 const {readFileSync}=await import('node:fs'),P=await import('./p187s.js'),{simulate,defaults,OX_BOUND,cal}=await import('./model.js'),{calibration}=await import('./calibrationFit.js');
 assert.ok(Math.abs(OX_BOUND-calibration.nmFlux[1]/calibration.after.oxFlux)<1e-12&&OX_BOUND>30&&OX_BOUND<45);
 assert.equal(cal({calibrated:0,oxBound:1}).ox,1);assert.equal(cal({calibrated:1,oxBound:0}).ox,calibration.fit.ox);assert.ok(cal({calibrated:1,oxBound:1}).ox<1);
 const run=x=>simulate({...defaults,duration:60,recovery:0,...x},{frames:false}),a=run({}),b=run({oxBound:1}),c=run({calibrated:1}),d=run({calibrated:1,oxBound:1});
 assert.equal(a.final.b,b.final.b);assert.equal(a.flux.oxidation,b.flux.oxidation);
 assert.equal(run({calibrated:1}).final.q,c.final.q,'starting state is not shared between the two oxidation bounds');
 assert.ok(Math.abs(d.flux.oxidation/c.flux.oxidation/OX_BOUND-1)<.01);assert.ok(Math.abs(d.final.c/c.final.c-1)<.01,'cytosolic dopamine keeps its calibrated value');
 const ck=JSON.parse(readFileSync(new URL('./p187s-nm-check.json',import.meta.url))),data=JSON.parse(readFileSync(new URL('./p187s-cal.json',import.meta.url)));assert.equal(ck.runs.length,8);
 const est=r=>P.rescaleYields(P.pick(data,{combo:r.combo,q:r.q,f:r.f}),{m:r.m,yq:r.yq,yh:r.yh,ox:OX_BOUND},true).b;
 for(const r of ck.runs){assert.ok(r.cal&&r.ox===1);assert.ok(Math.abs(est(r)/r.final.all.b-1)<.05);if(r.f===1)continue;const w=ck.runs.find(x=>x.f===1&&x.m===r.m&&x.yh===r.yh&&x.combo.join()===r.combo.join());assert.ok(Math.abs(est(r)/est(w)-r.final.all.b/w.final.all.b)<.03);}
 assert.ok(Math.max(...P.yieldRanges(data,1,'all',OX_BOUND).flatMap(r=>r.cells.map(c=>c.max)))<1.01,'upper bound, model DOPAL rate: mutant within 1%');
});

test('named conclusions: all hold on the stored runs; changing assumed rates fails the expected ones by name',async()=>{
 const {readFileSync}=await import('node:fs'),{evaluate,CLAIMS}=await import('./claims.js'),{calibration}=await import('./calibrationFit.js'),j=f=>JSON.parse(readFileSync(new URL('./'+f,import.meta.url)));
 const sets={def:j('p187s.json'),cal:j('p187s-cal.json'),checks:{yields:j('p187s-yield-check.json'),nm:j('p187s-nm-check.json')},calibration},failed=w=>evaluate(sets,w).filter(c=>!c.ok).map(c=>c.id);
 assert.equal(new Set(CLAIMS.map(c=>c.id)).size,CLAIMS.length);
 assert.deepEqual(failed({}),[],'a failing name here means a stated conclusion no longer matches the stored runs');
 assert.deepEqual(failed({m:1,yq:1,yh:1,ox:1}),[]);
 assert.deepEqual(failed({m:0,yh:.01}),['calibrated-mutant-invisible','calibrated-mutant-invisible-boutons','calibrated-dopal-dominates','calibrated-quinone-negligible','default-mutant-visible']);
 assert.deepEqual(failed({yq:10}),['calibrated-quinone-negligible','quinone-routing-shift-calibrated','quinone-routing-shift-default'],'range claims check the lowest case too');
 const lower={...sets,cal:{...sets.cal,runs:sets.cal.runs.map(r=>r.slow||r.f===1?r:{...r,final:Object.fromEntries(Object.entries(r.final).map(([k,v])=>[k,{...v,b:v.b*.9}]))})}};
 assert.ok(evaluate(lower).filter(c=>!c.ok).map(c=>c.id).includes('calibrated-mutant-invisible'),'a decrease also breaks a no-effect claim');
 assert.deepEqual(failed({m:.01}),['calibrated-dopal-dominates','calibrated-quinone-negligible','default-mutant-visible']);
 const hi=evaluate(sets,{ox:38}),lo=evaluate(sets,{});assert.deepEqual(hi.filter(c=>c.fixed).map(c=>c.value),lo.filter(c=>c.fixed).map(c=>c.value),'conclusions about stored runs ignore what-if');
 const broken={...sets,cal:{...sets.cal,runs:sets.cal.runs.map(r=>r.slow?r:{...r,final:Object.fromEntries(Object.entries(r.final).map(([k,v])=>[k,{...v,atp:1}]))})}};
 assert.deepEqual(evaluate(broken).filter(c=>!c.ok).map(c=>c.id),['calibrated-atp-dip','atp-independent-of-damage-yields']);
});
test('release per spike: vesicle size and site density cancel; rested release uses its published values',()=>{
 // Dreyer 2010 Eq. 1 backwards: the pool step is R × store / α whatever the vesicle holds.
 const pr=q=>.0005*K.vref*602.2/(K.rho*q),peak=q=>K.rho*pr(q)*q/(602.2*K.alphaStr);assert.ok(relative(peak(9800),peak(3000))<1e-12&&relative(peak(3000),.0005*K.vref/K.alphaStr)<1e-12);assert.ok(relative(pr(K.q),K.pr)<.03);
 // The replaced striatal value was the SNc value scaled by the volume fractions.
 assert.ok(relative(K.qSnc*K.alphaStr/K.alphaSnc,9800)<1e-12);
 assert.ok(relative(K.fOptical,.172*4.7/28.5)<1e-12&&relative(K.fRest,.172/28)<1e-12);assert.ok(relative(slicePulse({n:2,hz:10}).rises[1]/slicePulse().rises[0],.41)<1e-9);
 assert.ok(relative(slicePulse().peak,K.fRest*K.vref/K.alphaStr)<1e-12&&relative(slicePulse({frac:K.fRel}).peak,.14803)<1e-4);
 // Recovery: complete after minutes, and train data from two laboratories give rested fractions within a factor of two of the direct one.
 assert.ok(slicePulse({n:2,hz:1/120,seconds:130}).rises[1]/slicePulse().peak>.99);
 const est=restedEstimates();assert.equal(est.length,6);for(const x of est)assert.ok(x.frac/K.fOptical>.5&&x.frac/K.fOptical<2,`${x.id} ${x.hz}`);
});
test('one vesicle per releasing site: the optical fraction breaks the limit, the switch keeps it',()=>{
 const s=siteVesicles();
 // 60.7 µM over 0.104 sites per µm³ is 351,000 molecules a site; over 28 vesicles that sits between what one event releases (3,000) and what one vesicle holds (33,000).
 assert.ok(relative(s.perSite,351476)<1e-4&&s.content>K.q&&s.content<33000);
 assert.ok(s.optical>4&&s.optical<5);assert.ok(K.fRest/STP.fActive*STP.vesicles<=1+1e-12);
 assert.ok(relative(slicePulse().peak,s.ceiling)<1e-9);
 // The peak is set by inputs known to within several-fold, so landing near a measurement is weak evidence.
 assert.ok(siteVesicles({vesicles:90}).ceiling<.6&&siteVesicles({vesicles:15.6}).ceiling>3&&siteVesicles({q:K.q}).ceiling<.5);
});
test('run-down: event bookkeeping, off is unchanged, and resting dopamine and the store survive it',()=>{
 const tr=train();
 // Any split of an interval gives the same weights, across the onset seam and before t = 0.
 const go=dt=>{const dep=settled(tr).dep.slice();let a=0;for(let j=0;j<60/dt;j++)a+=weightedSpikes(tr,-20+j*dt,-20+(j+1)*dt,dep);return a;};assert.ok(relative(go(.25),go(.001953125))<1e-9);
 // Settled mean equals a long run, and unweighted counts are recovered when nothing runs down.
 const dep=settled(tr).dep.slice(),long=weightedSpikes(tr,-600,0,dep)/spikesBetween(tr,-600,0);assert.ok(relative(long,settled(tr).mean)<.02);
 const off=simulate({},{frames:false,state:true}),on=simulate({rundown:1},{frames:false,state:true}),multi=simulate({rundown:1,membrane:'multi'},{frames:false});
 assert.equal(defaults.rundown,0);assert.ok(relative(off.final.b,.0647311)<1e-5);
 console.log('Resting striatal ECS µM: default / run-down / run-down, 150 compartments',off.final.e,on.final.e,multi.final.e,'store at the end over start',off.final.v/off.series[0].v,on.final.v/on.series[0].v);
 assert.ok(on.final.e>.005&&on.final.e<.1&&multi.final.e>.005&&multi.final.e<.1);assert.ok(on.final.v/on.series[0].v>.94);
 const c=on.flux.cycle;assert.ok(relative(c.dat+c.ecsLoss,c.release)<.02);
 // Somatodendritic release keeps the constant fraction.
 assert.ok(relative(on.state.ez[0],off.state.ez[0])<.05);
 // A constant fraction big enough for slices has no resting level: release at 4 Hz outruns DAT.
 assert.ok(1.7*train('tonic',0,'multi').rate>K.vmaxStr);
});
test('linear uptake in the quantal kernel: fine for one site, wrong at pulse concentrations',()=>{
 const r=[1,2,5,10],lin=quantalSaturable(r,{linear:true}),mm=quantalSaturable(r),exact=r.map(x=>{let b=0;for(let t=1e-5;t<1;t*=1.01)b=Math.max(b,quantal(x,t));return b;});
 r.forEach((x,i)=>{assert.ok(relative(lin[i],exact[i])<.02,`${x} µm`);assert.ok(mm[i]>=lin[i]&&relative(mm[i],lin[i])<.1);});
 const half=c=>{const w=slicePulse({frac:c*K.alphaStr/K.vref}).rows;return w.find(x=>x.t>0&&x.e<c/2).t;},linear=Math.LN2/(K.vmaxStr/K.kmStr);
 assert.ok(half(1.7)>6*linear&&half(2.9)>10*linear&&half(.02)<1.3*linear);
});
test('ion-pumping cost: Ca²⁺ entry is counted, and the stored table has the stated ordering',()=>{
 const r=simulateNigra({duration:2000});assert.ok(r.atpCa>0&&r.atpCa<r.atp);
 const d=simulateNigra({duration:8000,warmup:10000,params:NIGRA_DUFOUR});assert.ok(d.atpCa/(d.atp+d.atpCa)>.2,'fitted set: Ca²⁺ is over a fifth of the pacemaking cost');
 const e=JSON.parse(readEnergy(new URL('./energy.json',import.meta.url)));
 for(const s of Object.values(e.sets)){const tot=m=>s[m].naAmolPerS+s[m].caAmolPerS;assert.ok(tot('silent')<tot('tonic')&&tot('tonic')<tot('burst'));assert.ok(s.tonic.perSpikeAmol>0);}
  // Same 10 s warm-up as scripts/energy.mjs: after 3 s the fitted cell has not settled (1.13 Hz against 1.27 Hz).
 assert.ok(relative(e.sets.dufour.tonic.caUMPerS,d.atpCa)<.05,`stored ${e.sets.dufour.tonic.caUMPerS} vs ${d.atpCa}`);
 assert.deepEqual(e.pyramidal,pyramidal());
 assert.ok(Object.values(e.pyramidal).every(c=>c.perSpikeAmol>e.sets.dufour.burst.perSpikeAmol));
});

test('3-D viewer cube: conserves dopamine, holds the tonic level, follows firing rate and DAT, and occupancy reaches equilibrium',async()=>{
 const {liveCube,tonicLevel,encode,positions,layerRange,layerValues}=await import('./viewer3d.js'),{T}=await import('./tissue.js');
 const a=liveCube({seed:3});for(let j=0;j<2500;j++)a.step();const s=a.stats();
 assert.ok(Math.abs(s.residual)<1e-9*Math.max(1,s.mass),`residual ${s.residual}`);assert.ok(s.released>20);
 // 1 s at the default rate stays near the level where release equals uptake.
 assert.ok(s.mean>.5*tonicLevel(4)&&s.mean<2*tonicLevel(4),`${s.mean} vs ${tonicLevel(4)}`);
 // Silent with DAT on: the field drains and occupancy follows; D2 (20 nM) stays above D1 (1.5 µM).
 const q=liveCube({seed:3});for(let j=0;j<5000;j++)q.step({hz:0});const sq=q.stats();assert.ok(sq.mean<.05*s.mean&&sq.released===0);assert.ok(sq.d2>sq.d1&&sq.d1>=0);
 // DAT fully blocked: nothing is removed and the level rises above the control.
 const b=liveCube({seed:3});for(let j=0;j<2500;j++)b.step({dat:0});const sb=b.stats();assert.equal(b.removed,0);assert.ok(sb.mean>s.mean);
 // Faster firing raises the level; a burst raises the peak.
 const f=liveCube({seed:3});for(let j=0;j<2500;j++)f.step({hz:12});assert.ok(f.stats().mean>1.5*s.mean);
 const u=liveCube({seed:3});u.burstNow();let peak=0;for(let j=0;j<700;j++){u.step();peak=Math.max(peak,u.stats().max);}assert.ok(peak>2*s.max,`${peak} ${s.max}`);
 // Uniform field, no firing, no uptake: occupancy settles at c/(c+Kd).
 const e=liveCube({seed:1,hz:0});e.g.c.fill(.1);for(let j=0;j<10000;j++)e.step({hz:0,dat:0});const se=e.stats();assert.ok(Math.abs(se.d1-.1/(.1+T.kd1))<1e-4&&Math.abs(se.d2-.1/(.1+T.kd2))<1e-4);
 // Two overlapping bursts keep every spike at its own time; the balance level is exact near saturation.
 const w=liveCube({seed:2,hz:0});w.burstNow();for(let j=0;j<125;j++)w.step({hz:0});w.burstNow();assert.ok(w.burst.every((x,i)=>i===0||x>=w.burst[i-1]));let fired=0;const before=w.burst.length;for(let j=0;j<125;j++)w.step({hz:0});assert.equal(before-w.burst.length,2);
 const {balanceLevel}=await import('./viewer3d.js');assert.ok(Math.abs(balanceLevel(4,.11)-.2*.4934/(.495-.4934))<5&&balanceLevel(4,.11)>40);assert.equal(balanceLevel(12,.1),Infinity);assert.ok(Math.abs(balanceLevel(4,1)-tonicLevel(4))<1e-12);
 const bytes=encode(e,'d2');assert.ok(Math.abs(bytes[0]/255-se.d2)<.01);assert.equal(encode(e,'da').length,8000);
 // Neuron positions: reconstructed nodes keep their traced coordinates and every value is finite.
 for(const name of ['Meza2018','MYUX119']){const g=geometry(2,name),P=positions(g);assert.ok(P.every(Number.isFinite));
  // Generated arbor: every node sits one node length from its parent, it spreads in all three dimensions, and the layout is reproducible.
  for(let i=g.real+1;i<g.n;i++){const q=g.parent[i];assert.ok(Math.abs(Math.hypot(P[3*i]-P[3*q],P[3*i+1]-P[3*q+1],P[3*i+2]-P[3*q+2])-g.nodes[i].len)<1e-3);}
  for(const k of [0,1,2]){let lo=1e9,hi=-1e9;for(let i=g.real;i<g.n;i++){lo=Math.min(lo,P[3*i+k]);hi=Math.max(hi,P[3*i+k]);}assert.ok(hi-lo>20,`arbor extent ${hi-lo}`);}
  assert.deepEqual(positions(g),P);const raw=positions(g,7,false);assert.ok(Math.abs(raw[3]-g.nodes[1].px)<1e-3&&Math.abs(raw[5]-g.nodes[1].pz)<1e-3);
  // Display smoothing moves no traced node by more than 3 µm and leaves the soma in place.
  let moved=0;for(let i=0;i<g.real;i++)moved=Math.max(moved,Math.hypot(P[3*i]-raw[3*i],P[3*i+1]-raw[3*i+1],P[3*i+2]-raw[3*i+2]));assert.ok(moved>0&&moved<3,`moved ${moved}`);assert.equal(P[0],raw[0]);}
 const run=simulate({duration:20,recovery:0});const [lo,hi]=layerRange(run.frames,'q',run.params);assert.ok(lo>0&&hi>lo);assert.equal(layerValues(run.frames[1],'nqo1',run.params).length,run.geom.n);
});
test('3-D viewer firing replay matches the run\'s spike train and transport dots stay on the branches',async()=>{
 const {spikeTimes,spikeReach,pathLength,cargo,positions}=await import('./viewer3d.js'),{train,spikesBetween,geometry}=await import('./model.js');
 for(const mode of ['tonic','burst','silent']){const tr=train(mode,0,'one');for(const [a,b] of [[0,7.3],[tr.start-1,tr.start+2.5*tr.period],[55.2,91.7]]){const s=spikeTimes(tr,a,b);assert.equal(s.length,spikesBetween(tr,a,b),`${mode} ${a}-${b}`);assert.ok(s.every((x,i)=>x>=a&&x<b&&(!i||x>=s[i-1])));}}
 // Split windows give the same spikes as one window.
 const tr=train('burst',0,'one'),whole=spikeTimes(tr,18,47);let parts=[];for(let t=18;t<47;t+=.0167)parts=parts.concat(spikeTimes(tr,t,Math.min(47,t+.0167)));assert.equal(parts.length,whole.length);
 const g=geometry(2,'MYUX119'),P=positions(g),L=pathLength(g,P);assert.equal(L[0],0);assert.equal(L[g.real],0);for(let i=1;i<g.n;i++)if(i!==g.real)assert.ok(L[i]>L[g.parent[i]]);
 assert.ok(spikeReach(g,tr).every(x=>x===1));const r=spikeReach({n:3,sec:Int32Array.from([0,1,-1])},{sectionRate:[4,1]});assert.deepEqual(Array.from(r),[1,.25,1]);
 const c=cargo(g,P,120);assert.equal(c.count,120);const tree0=Array.from(c.tip,i=>i<g.real);for(let k=0;k<4000;k++)c.step(1.3);assert.ok(tree0.some(x=>x)&&tree0.some(x=>!x));assert.deepEqual(Array.from(c.tip,i=>i<g.real),tree0);
 // Every dot lies on the segment below some node: its distance to that segment is zero.
 for(let j=0;j<c.count;j++){let best=1e9;for(let i=1;i<g.n;i++){if(i===g.real)continue;const q=g.parent[i],d=[0,1,2].map(k=>P[3*i+k]-P[3*q+k]),w=[0,1,2].map(k=>c.pos[3*j+k]-P[3*q+k]),l2=d[0]**2+d[1]**2+d[2]**2,f=Math.max(0,Math.min(1,l2?(w[0]*d[0]+w[1]*d[1]+w[2]*d[2])/l2:0));best=Math.min(best,Math.hypot(...[0,1,2].map(k=>w[k]-f*d[k])));}assert.ok(best<1e-3,`dot ${j} off branch by ${best}`);}
});
test('optional arbor structure: off by default, lost with damage above rest, regrown by the plasticity drug',async()=>{
 const {simulate,simulateSlow,X}=await import('./model.js'),q={firing:'burst',vmat:.5,duration:60,recovery:0};
 const off=simulate(q,{frames:false}),rest=simulate({duration:60,recovery:0,axonLoss:1},{frames:false}),on=simulate({...q,axonLoss:1}),hard=simulate({...q,axonLoss:5},{frames:false});
 assert.equal(off.final.x,1);assert.ok(Math.abs(rest.final.x-1)<1e-3,'an unstressed cell keeps its arbor');
 assert.ok(hard.final.x<on.final.x&&on.final.x<.999);
 // Only the striatal arbor changes, and fewer intact boutons release less.
 const f=on.frames.at(-1),g=on.geom;for(let i=0;i<g.n;i++)if(g.zone[i]===0)assert.equal(f.x[i],1);
 const rel=r=>r.flux.cycle.release;assert.ok(rel(hard)<rel(on)&&rel(on)<rel(off));
 // Monotone loss without the drug.
 for(let k=1;k<on.series.length;k++)assert.ok(on.series[k].x<=on.series[k-1].x+1e-12);
 const drug=simulateSlow({plast:1},{hours:6}),half=simulateSlow({plast:.5},{hours:6}),none=simulateSlow({},{hours:6}),goal=t=>1+X.gain*(1-Math.exp(-t/X.tau));
 assert.equal(none.final.x,1);assert.ok(Math.abs(drug.final.x-goal(6*3600))<1e-3);assert.ok(half.final.x>1&&half.final.x<drug.final.x);
 const hurt=simulateSlow({vmat:.7,axonLoss:1},{hours:6}),both=simulateSlow({vmat:.7,axonLoss:1,plast:1},{hours:6}),calm=simulateSlow({axonLoss:1},{hours:6});
 assert.ok(Math.abs(calm.final.x-1)<1e-6);assert.ok(hurt.final.x<.95&&both.final.x>hurt.final.x);
 // A protected period before a synthesis pulse earns no credit against the pulse's damage.
 assert.ok(simulateSlow({iron:.5,load:10,axonLoss:1},{hours:24,schedule:'pulse'}).final.x<.9);
});

test('optional axonal transport: off by default, unstressed cell stays supplied, blockade and low production starve boutons',async()=>{
 const {simulate,simulateSlow,T}=await import('./model.js'),q={firing:'burst',vmat:.3,load:3,duration:120,recovery:0};
 const off=simulate(q,{frames:false}),on=simulate({...q,cargo:1}),free=simulate({...q,cargo:1,cargoHit:0},{frames:false});
 assert.equal(off.final.sv,1);assert.equal(off.final.me,1);
 // Machinery lasts days, so minutes of stress leave the chemistry unchanged to 1e-4 while cargo in transit already falls.
 assert.ok(Math.abs(on.final.b/off.final.b-1)<1e-4);
 assert.ok(on.final.me<.999&&on.final.me<on.final.mv&&free.final.me>.999);
 const f=on.frames.at(-1);assert.ok(f.mv&&f.se&&!f.gap&&!f.b0);assert.ok(!simulate({duration:10,recovery:0}).frames[0].mv);
 for(const k of ['mv','mm','me','sv','sm','se'])for(let i=0;i<on.geom.n;i++)assert.ok(Number.isFinite(f[k][i])&&f[k][i]>=0&&f[k][i]<1.01);
 const rest=simulateSlow({cargo:1},{hours:24}),none=simulateSlow({},{hours:24});
 for(const k of ['sv','sm','se'])assert.ok(Math.abs(rest.final[k]-1)<1e-3);
 assert.ok(Math.abs(rest.final.b/none.final.b-1)<1e-3);
 // Full blockade: each delivered pool decays with its own half-life.
 const block=simulateSlow({cargo:1,motor:0},{hours:24});
 for(const c of T.kinds)assert.ok(Math.abs(block.final['s'+c]-Math.pow(.5,1/T.half[c]))<2e-3);
 assert.ok(block.final.v<rest.final.v);
 // Halved production: fast cargo arrives within hours, the slow enzyme needs about 21 h to cross the 4 mm gap (its small early fall is cargo lost to the extra damage).
 const early=simulateSlow({cargo:1,cargoMake:.5},{hours:6}),half=simulateSlow({cargo:1,cargoMake:.5},{hours:24});
 assert.ok(Math.abs(early.final.mv-.5)<.01&&early.final.me>.9&&half.final.me<.7&&half.final.sv<.95&&half.final.sv>.85&&half.final.se>half.final.sv);
 // Damage retained because repair is lowered counts as damage above the unstressed cell.
 assert.ok(simulateSlow({cargo:1,repair:.3},{hours:24}).final.me<rest.final.me-.02);
 // Slower motors pile cargo up instead of delivering less.
 const slow=simulateSlow({cargo:1,motor:.5},{hours:24});
 assert.ok(slow.final.mv>1.9&&Math.abs(slow.final.sv-1)<.01);
});

test('optional full-size arbor and conduction cost: off by default, same bouton chemistry, larger totals, supply falls with branch order',async()=>{
 const {simulate,simulateSlow,geometry,arborBurden,A,spikeATP}=await import('./model.js'),q={firing:'burst',vmat:.5,duration:120,recovery:0};
 const small=arborBurden(geometry(2,'MYUX119')),big=arborBurden(geometry(2,'MYUX119',1));
 assert.ok(Math.abs(small.length-400)<1e-6&&small.boutons===66&&Math.abs(big.length-467000)<1e-3&&big.boutons===77833);
 // Least Na+ charge: 1 µF/cm² × 100 mV over the membrane, 1 ATP per 3 Na+.
 assert.ok(Math.abs(spikeATP(.15)-46.06)<.01&&Math.abs(big.spikeAmol/small.spikeAmol-big.volume/small.volume)<.02*big.spikeAmol/small.spikeAmol&&big.spikeAmol>2000&&big.spikeAmol<2700);
 const a=simulate(q,{frames:false}),b=simulate({...q,arbor:1});
 assert.equal(a.levels,null);assert.equal(b.levels.length,A.levels);assert.equal(a.flux.atpNa,0);
 // A bouton's chemistry does not depend on arbor size: bouton means agree within 0.5%.
 for(const k of ['c','v','b','atp'])assert.ok(Math.abs(b.final[k]/a.final[k]-1)<5e-3,k);
 // Conduction cost lowers arbor ATP at rest and further in bursts, and leaves the cell body alone.
 const rest=simulate({duration:120,recovery:0,arbor:1,axonCost:1},{frames:false}),burst=simulate({...q,arbor:1,axonCost:1},{state:true});
 assert.ok(rest.final.atp>.75&&rest.final.atp<.9&&burst.challengeEnd.atp<rest.final.atp+.05&&burst.flux.atpNa>0);
 assert.ok(burst.state.atp[0]>.98);
 // The reduced hours geometry without the full arbor has no arbor to total; conduction-cost runs start at rest for the chosen membrane.
 assert.equal(simulateSlow({axonCost:1},{hours:1}).burden,null);
 const du=simulate({duration:60,recovery:0,axonCost:1,membrane:'dufour'},{frames:false});
 assert.ok(Math.abs(du.series[0].atp-du.final.atp)<.01);
 // Hours: with transport on, damage along a longer path starves distal branch orders more; an unstressed full-size cell stays supplied.
 const calm=simulateSlow({cargo:1,arbor:1},{hours:24}),hit=simulateSlow({cargo:1,arbor:1,load:3},{hours:24});
 for(const l of calm.levels)assert.ok(Math.abs(l.sv-1)<1e-3&&Math.abs(l.se-1)<2e-3);
 for(let i=1;i<A.levels;i++)assert.ok(hit.levels[i].sv<hit.levels[i-1].sv&&hit.levels[i].mv<hit.levels[i-1].mv);
 assert.ok(hit.levels.at(-1).sv<.97&&hit.levels[0].sv>hit.levels.at(-1).sv+.02);
});

test('optional slow degeneration: off by default, unstressed cell keeps its arbor, stress loses arbor towards a balance with regrowth, cell-body survival follows',async()=>{
 const {simulateSlow,defaults,D,WEEKS}=await import('./model.js');
 assert.equal(defaults.degen,0);assert.deepEqual(WEEKS,[4,12,24]);
 const off=simulateSlow({load:3},{hours:72}),on72=simulateSlow({load:3,degen:1},{hours:72});
 assert.equal(off.final.x,1);assert.equal(off.final.alive,1);
 // three days are short against the 8-week time constant, and the chemistry is the same within 2%
 assert.ok(on72.final.x<1&&on72.final.x>.9);assert.ok(Math.abs(on72.final.b/off.final.b-1)<.02);
 const rest=simulateSlow({degen:1},{hours:672}),hit=simulateSlow({load:3,degen:1},{hours:672}),half=simulateSlow({load:3,degen:.5},{hours:672});
 assert.ok(Math.abs(rest.final.x-1)<1e-3&&rest.final.alive>.9999);
 assert.ok(hit.final.x<.8&&hit.final.x>.5&&hit.final.alive<1&&hit.final.alive>.9);
 assert.ok(half.final.x>hit.final.x&&half.final.alive>hit.final.alive);
 assert.equal(hit.series.at(-1).day,28);
 for(let i=1;i<hit.series.length;i++)assert.ok(hit.series[i].alive<=hit.series[i-1].alive);
 assert.ok(D.loss>0&&D.sprout>0&&D.die>0);
 assert.throws(()=>simulateSlow({},{hours:100}));assert.throws(()=>simulateSlow({},{hours:672,schedule:'pulse'}));
});

test('optional plasticity-drug pharmacology: off by default, published occupancy curve, growth needs TrkB and mTOR, lasts after the drug is gone and fades',async()=>{
 const {simulateSlow,defaults,drugLevel,occupancy,P}=await import('./model.js');
 assert.equal(defaults.drugPeak,0);
 let peak=0,when=0;for(let h=0;h<12;h+=.05){const c=drugLevel(h*3600,10);if(c>peak){peak=c;when=h;}}
 assert.ok(Math.abs(peak-10)<.01&&when>1.5&&when<2.5);
 assert.ok(Math.abs(drugLevel(20*3600,10)/drugLevel(17*3600,10)-.5)<.01);
 assert.ok(Math.abs(occupancy(P.ec50)-P.occMax/2)<1e-12&&occupancy(1e6)<P.occMax);
 assert.ok(drugLevel(7.1*86400,10,7)>drugLevel(7.1*86400,10)+5);
 const off=simulateSlow({},{hours:72}),on=simulateSlow({drugPeak:15},{hours:72});
 assert.equal(off.final.x,1);assert.equal(off.final.drug,undefined);
 assert.ok(on.final.x>1.09&&on.final.x<1.1);
 // the drug is gone after a day but the signal and the growth are not
 const d1=on.series.find(m=>m.hour>=24);assert.ok(d1.occ<.05&&d1.growSig>.8);
 assert.ok(Math.abs(on.final.b/off.final.b-1)<.01);
 assert.equal(simulateSlow({drugPeak:15,trkb:0},{hours:72}).final.x,1);
 const noMtor=simulateSlow({drugPeak:15,mtor:0},{hours:72});assert.equal(noMtor.final.x,1);assert.ok(noMtor.final.growSig>.3);
 const month=simulateSlow({drugPeak:15},{hours:672}),weekly=simulateSlow({drugPeak:15,drugEvery:7},{hours:672});
 assert.ok(month.final.x>1.05&&month.final.x<1.09&&weekly.final.x>month.final.x);
 // samples are hours apart in weeks runs; each reports the highest level since the previous one, so every weekly peak is shown
 assert.equal(weekly.series.filter((m,i,a)=>i>0&&i<a.length-1&&m.occ>.6&&m.occ>=a[i-1].occ&&m.occ>a[i+1].occ).length,4);
});

test('optional dendrites and firing: off by default, shorter dendrites raise the response to burst input, dendrites follow the structure laws only when asked',async()=>{
 const {simulateSlow,defaults,train,dendScale}=await import('./model.js');
 assert.equal(defaults.dendrite,1);assert.equal(defaults.dendFollow,0);
 // the one-compartment membrane has no dendrites
 assert.equal(train('burst',0,'one',.5),train('burst',0,'one'));assert.equal(dendScale(null,null,{membrane:'one',dendrite:.5}),1);
 assert.equal(train('burst',0,'multi',1),train('burst',0,'multi'));
 const full=train('burst',0,'multi'),half=train('burst',0,'multi',.5);
 assert.ok(half.rate>full.rate*1.05&&half.rate<full.rate*1.3);
 // per unit of remaining volume the Na⁺ pumping cost is lower without the dendritic entry
 assert.ok(half.atp<full.atp);
 assert.equal(dendScale(null,null,{membrane:'multi',dendrite:.04}),.3);assert.equal(dendScale(null,null,{membrane:'multi',dendrite:.74}),.7);
 const q={load:3,degen:1},off=simulateSlow(q,{hours:672}),on=simulateSlow({...q,dendFollow:1},{hours:672});
 assert.equal(off.final.xd,1);assert.ok(on.final.xd<.75&&on.final.xd>.5);
 // with the one-compartment membrane nothing else changes
 assert.equal(on.final.x,off.final.x);assert.equal(on.final.b,off.final.b);assert.equal(on.final.dend,undefined);
});
