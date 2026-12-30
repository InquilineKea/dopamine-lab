/*
 * Independent, inexpensive numerical verification contracts.
 * Run: node --test src/validation.test.js
 * Synthetic test data: no claims of biological calibration.
 */
import test from 'node:test';
import assert from 'node:assert/strict';
import {geometry, solveTree, workspace, defaults, simulate, spikesBetween, weightedSpikes, STP, neurons, quinoneSinks, quinoneRates, fields} from './model.js';

import {diagnostics, VAR} from './diagnostics.js';
import {phaseFactors} from './redox.js';

const abs=(a,b,tol,label='')=>assert.ok(Math.abs(a-b)<=tol,`${label}: ${a} != ${b} (tol ${tol})`);
const relative=(a,b,tol=2e-10,label='')=>abs(a,b,tol*Math.max(1,Math.abs(b)),label);
const amount=(g,a,mask=()=>true)=>a.reduce((s,x,i)=>s+(mask(i)?g.volume[i]*x:0),0);
const zeros=n=>new Float64Array(n);
// Deterministic pseudo-random values are for synthetic numerical cases, not uncertainty estimates.
function rng(seed){return ()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296;};}
function synthetic(seed,n){
 const rand=rng(seed),parent=new Int32Array(n),volume=new Float64Array(n),conduct=new Float64Array(n);
 const old=new Float64Array(n),source=new Float64Array(n),sink=new Float64Array(n);
 parent[0]=-1;
 for(let i=0;i<n;i++){
  if(i)parent[i]=Math.floor(rand()*i);
  volume[i]=.02+8*rand()**2;conduct[i]=i?(i%5===0?0:.002+4*rand()**2):0;
  old[i]=20*rand();source[i]=3*rand();sink[i]=5*rand();
 }
 return {g:{n,parent,volume,conduct},old,source,sink};
}
// Build the backward-Euler equations directly and solve by dense Gaussian elimination
// with partial pivoting, independent of the solver's tree elimination order.
function denseReference(g,old,source,sink,diff,dt){
 const A=Array.from({length:g.n},()=>new Float64Array(g.n+1));
 for(let i=0;i<g.n;i++){
  A[i][i]=g.volume[i]*(1+dt*sink[i]);A[i][g.n]=g.volume[i]*(old[i]+dt*source[i]);
  if(i){const j=g.parent[i],w=dt*diff*g.conduct[i];A[i][i]+=w;A[j][j]+=w;A[i][j]-=w;A[j][i]-=w;}
 }
 for(let k=0;k<g.n;k++){
  let r=k;for(let i=k+1;i<g.n;i++)if(Math.abs(A[i][k])>Math.abs(A[r][k]))r=i;
  [A[k],A[r]]=[A[r],A[k]];
  for(let i=k+1;i<g.n;i++){
   const f=A[i][k]/A[k][k];for(let j=k;j<=g.n;j++)A[i][j]-=f*A[k][j];
  }
 }
 const out=zeros(g.n);
 for(let i=g.n-1;i>=0;i--){let v=A[i][g.n];for(let j=i+1;j<g.n;j++)v-=A[i][j]*out[j];out[i]=v/A[i][i];}
 return out;
}
function tree(g,old,source,sink,diff,dt){const out=zeros(g.n);solveTree(g,old,source,sink,diff,dt,out,workspace(g.n));return out;}
function residual(g,old,source,sink,newC,diff,dt){
 const flux=zeros(g.n);
 for(let i=1;i<g.n;i++){const j=g.parent[i],f=diff*g.conduct[i]*(newC[j]-newC[i]);flux[i]+=f;flux[j]-=f;}
 return Array.from(newC,(x,i)=>{
  const lhs=g.volume[i]*(x-old[i]),rhs=dt*(g.volume[i]*(source[i]-sink[i]*x)+flux[i]);
  return Math.abs(lhs-rhs)/Math.max(1,Math.abs(lhs),Math.abs(rhs),Math.abs(g.volume[i]*x));
 });
}
test('independent dense-system oracle: heterogeneous, stiff, branched, and disconnected trees',()=>{
 let maxScaledError=0,maxScaledResidual=0,cases=0;const regimes=new Map();
 for(let seed=1;seed<=12;seed++)for(const [diff,dt] of [[0,.25],[.3,.01],[206,.25],[1000,5]]){
  const {g,old,source,sink}=synthetic(seed,8+seed),a=tree(g,old,source,sink,diff,dt),b=denseReference(g,old,source,sink,diff,dt);
  const key=diff+' × '+dt,row=regimes.get(key)||{diff,dt,n:0,maxScaledError:0,maxScaledResidual:0};row.n++;
  for(let i=0;i<g.n;i++){
   const err=Math.abs(a[i]-b[i])/Math.max(1,Math.abs(b[i]));
   maxScaledError=Math.max(maxScaledError,err);row.maxScaledError=Math.max(row.maxScaledError,err);
   assert.ok(a[i]>=0&&Number.isFinite(a[i]));relative(a[i],b[i],2e-9,'dense reference');
  }
  const rs=residual(g,old,source,sink,a,diff,dt);maxScaledResidual=Math.max(maxScaledResidual,...rs);row.maxScaledResidual=Math.max(row.maxScaledResidual,...rs);regimes.set(key,row);
  assert.ok(Math.max(...rs)<2e-9,'discrete equation residual');
  relative(amount(g,a)-amount(g,old),dt*(amount(g,source)-amount(g,a.map((x,i)=>x*sink[i]))),2e-8,'reaction-diffusion budget');
  cases++;
 }
 console.log(JSON.stringify({cases,maxScaledError,maxScaledResidual,regimes:[...regimes.values()]}));
});
test('two finite volumes: analytic decay of the concentration contrast and exact amount conservation',()=>{
 const g={n:2,parent:Int32Array.of(-1,0),volume:Float64Array.of(2,7),conduct:Float64Array.of(0,.4)};
 const old=Float64Array.of(8,.25),z=zeros(2),D=206,dt=.25;
 const a=tree(g,old,z,z,D,dt);
 const expected=(old[0]-old[1])/(1+dt*D*g.conduct[1]*(1/g.volume[0]+1/g.volume[1]));
 relative(a[0]-a[1],expected);relative(amount(g,a),amount(g,old));
 // Without reaction, one backward-Euler step obeys the discrete maximum principle.
 assert.ok(a.every(v=>v>=.25&&v<=8));
});
test('all morphology domains: finite geometry, rooted topology and one disconnected terminal cable',()=>{
 for(const name of neurons)for(const dx of [1,2]){
  const g=geometry(dx,name);
  assert.equal(g.parent[0],-1);assert.equal(g.nodes.length,g.n);
  assert.ok(g.volume.every(x=>Number.isFinite(x)&&x>0));
  assert.ok(g.conduct.every(x=>Number.isFinite(x)&&x>=0));
  for(let i=1;i<g.n;i++)assert.ok(g.parent[i]>=0&&g.parent[i]<i);
  const zeroEdges=[...g.conduct].map((x,i)=>x===0&&i>0?i:null).filter(x=>x!==null);
  assert.deepEqual(zeroEdges,[g.real],name);
  assert.ok(g.zone.slice(0,g.real).every(x=>x===0)&&g.zone.slice(g.real).every(x=>x===1));
  assert.ok(g.zoneVol.every(x=>x>0));
  for(const zone of [0,1]){
   const v=g.volume.reduce((s,x,i)=>s+(g.zone[i]===zone?x*g.up[i]:0),0);
   relative(g.zoneVol[zone],v);
  }
 }
 console.log(JSON.stringify({morphologies:neurons.length,meshes:2*neurons.length}));
});
test('isolated terminal mass is conserved within each component, not merely across the full neuron',()=>{
 const g=geometry(2),z=zeros(g.n),old=Float64Array.from(g.zone,x=>x?1:0);
 old[g.n-1]=20;
 const a=tree(g,old,z,z,1000,5),mid=i=>g.zone[i]===0,terminal=i=>g.zone[i]===1;
 // A graph with a zero-conductance parent edge must not pass the impulse to its parent.
 assert.ok(a.slice(0,g.real).every(x=>x===0));
 relative(amount(g,a,mid),amount(g,old,mid));
 relative(amount(g,a,terminal),amount(g,old,terminal));
});
test('independent spike oracle: half-open intervals, onset, negative time and run-down partition invariance',()=>{
 const tr={onset:Float64Array.of(.25,.75),spikes:Float64Array.of(0,.5,1.5),start:2,period:2};
 // Explicit calendar independent from cumulative() and spikeTime() in model.js.
 const events=[-4,-3.5,-2.5,-2,-1.5,-.5,.25,.75,2,2.5,3.5,4,4.5,5.5,6,6.5,7.5];
 const spans=[[-3.75,-.5],[-3.75,.75],[-.5,2],[.25,2.5],[2,4],[3.5,6.5],[6,7.75]];
 const d0=[.11,.23],oracle=(a,b,dep)=>{
  const chosen=events.filter(t=>t>=a&&t<b);let t=a,sum=0;
  for(const x of chosen){
   for(let j=0;j<dep.length;j++)dep[j]*=Math.exp(-(x-t)/STP.tau[j]);
   const avail=1-dep.reduce((x,y)=>x+y,0);sum+=avail;
   for(let j=0;j<dep.length;j++)dep[j]+=STP.w[j]*STP.u*avail;
   t=x;
  }
  for(let j=0;j<dep.length;j++)dep[j]*=Math.exp(-(b-t)/STP.tau[j]);
  return {sum,dep,count:chosen.length};
 };
 for(const [a,b] of spans){
  const truth=oracle(a,b,d0.slice()),full=Float64Array.from(d0),parts=Float64Array.from(d0);
  assert.equal(spikesBetween(tr,a,b),truth.count);
  const total=weightedSpikes(tr,a,b,full),m=(a+b)/2;
  const part=weightedSpikes(tr,a,m,parts)+weightedSpikes(tr,m,b,parts);
  relative(total,truth.sum);relative(total,part);
  for(let j=0;j<full.length;j++){relative(full[j],truth.dep[j]);relative(full[j],parts[j]);}
 }
});
test('frame integrity and endpoint challenge snapshot: two supported schedules, same challenge',()=>{
 // Keep runtime bounded: use 60 s challenge, 0 vs 120 s recovery and a 2-µm default mesh.
 const p={...defaults,duration:60,load:3,vmat:.3,gsh:.25};
 const quick=simulate({...p,recovery:0});
 const long=simulate({...p,recovery:120});
 for(const run of [quick,long]){
  assert.equal(run.frames.length,run.series.length);
  assert.equal(run.series[0].t,0);assert.equal(run.final.t,run.params.duration+run.params.recovery);
  assert.equal(run.challengeEnd.t,p.duration);
  for(let j=0;j<run.series.length;j++){
   const f=run.frames[j],m=run.series[j];
   if(j)assert.ok(m.t>run.series[j-1].t);
   for(const k of ['b','bq','bl','bh','atp','nad','e'])assert.equal(f[k].length,run.geom.n);
   let bSum=0,vSum=0;for(let i=0;i<run.geom.n;i++){
    assert.ok(f.b[i]>=0&&Number.isFinite(f.b[i]));
    relative(f.b[i],f.bq[i]+f.bl[i]+f.bh[i],2e-7,'Float32 damage routes');
    if(run.geom.nodes[i].region==='bouton'){bSum+=f.b[i]*run.geom.volume[i];vSum+=run.geom.volume[i];}
   }
   relative(m.b,bSum/vSum,2e-7,'frame vs full-precision summary');
  }
 }
 // All state fields except the interval-averaged extracellular readout must agree
 // across the two sampling cadences at the physical end of the challenge.
 for(const k of ['b','bq','bl','bh','c','v','q','g','atp','nad','whole']){
  relative(quick.challengeEnd[k],long.challengeEnd[k],1e-10,`challenge-end ${k}`);
 }
});

test('quinone diagnostic rate uses the protein-adduct control exactly as chemistry does',()=>{
 // Synthetic uniform state: no averaging error. Calculate the first-order loss coefficient
 // as the sum of five independently identified branches, using the same control definitions.
 // No need to run the biological model to verify this algebraic readout.
 const m={t:60,g:300,nad:.8,bq:1,bl:2,bh:3,b:6,atp:.9,q:1,synDrop:20,defense:.5};
 for(const extended of [0,1])for(const quinoneAdduct of [0,.3,1,3,8]){
  const p={...defaults,duration:60,extended,quinoneAdduct,adduction:1.7,diffusion:2.5,ledger:0};
  const q=quinoneSinks(p,m.g,quinoneRates(p.ph)),phase=extended?phaseFactors(m.synDrop,p):{gsh:1,protein:1};
  const expected=q.qg*phase.gsh+q.qy+q.qa+q.qp*phase.protein*quinoneAdduct+q.qc;
  const d=diagnostics({params:p,series:[{...m,t:0},m],challengeEnd:m});
  relative(d.kAll,expected,1e-12,'kAll must include quinoneAdduct');
  assert.equal(d.DQ,fields.q.diff*p.diffusion);
  relative(d.DaAll,expected*VAR.r**2/d.DQ,1e-12,'DaAll');
  relative(d.reachQ,Math.sqrt(d.DQ/expected),1e-12,'reachQ');
 }
});
