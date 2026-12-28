// 3-D extracellular dopamine in a periodic cube of striatal neuropil, with an analytic near field around each release.
// Values marked "spec" are the user-supplied Phase 2 specification; they differ slightly from the Rice & Cragg values used elsewhere in this app (model.js K).
// Assumed here, not sourced: D1/D2 unbinding rates, the eligibility rule, population-synchronous bursts and regular tonic firing with random phases.
import {L as ledger} from './model.js';
import {spineDensity} from './spines.js';
export const T={
 L:20,          // cube side, µm (spec)
 alpha:.21,     // extracellular volume fraction (spec; Rice & Cragg 2008)
 D:310,         // apparent diffusivity D0/λ², µm²/s, λ = 1.57 (spec)
 cmol:1.6605e-3,// µM·µm³ per molecule
 q0:10000,      // molecules per full vesicle (spec; model.js uses 3000 from Pothos 1998)
 pr:.06,        // release probability per spike and active site (spec). Dreyer 2010 derived 6% from a 4–20 Hz train average, so it is too low for the first pulse after rest (see K.fRest in model.js)
 rho:.104,      // varicosities per µm³ (Rice & Cragg 2008)
 active:.25,    // fraction of varicosities with an active zone (spec)
 vmax:4.5,km:.2,// DAT, µM/s and µM (spec)
 kd1:1.5,kd2:.02,// D1 and D2 dissociation constants, µM (spec)
 tauE:1,        // eligibility decay, s (spec)
 handoff:.002,  // earliest age at which the analytic near field is handed to the grid, s (spec: 1–2 ms); delayed until the Gaussian spans 1.5 voxels
};
// Centre-to-centre spacing of spines along one dendrite, µm = 1 / measured spines per µm (spines.js). Cortical pyramidal-type cells, not striatal MSNs.
export const spacings=Object.entries(spineDensity).flatMap(([k,d])=>[{key:k,cut:1,perUm:d.perUm,um:+(1/d.perUm).toFixed(2)},{key:k,cut:0,perUm:d.uncut,um:+(1/d.uncut).toFixed(2)}]);
export const tissueDefaults={spacing:+(1/spineDensity.microns.perUm).toFixed(2),dat:1,fill:1,n:20,seed:1,trials:8,burstN:5,burstHz:20,tonicHz:4,delay:.1,sync:1,koff1:10,koff2:1,warm:.3,window:1.5,hybrid:1,uptake:1,rel:1};
const rng=a=>()=>{a|=0;a=a+0x6D2B79F5|0;let t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296;};
// Abramowitz & Stegun 7.1.26, absolute error below 1.5e-7.
export const erfc=x=>{const t=1/(1+.3275911*x);return x>6?0:t*(.254829592+t*(-.284496736+t*(1.421413741+t*(-1.453152027+t*1.061405429))))*Math.exp(-x*x);};
// Free-diffusion Green's function for an amount a (µM·µm³ of extracellular space) released at a point: concentration, and its time integral between two ages.
export const near=(a,r,t,D=T.D)=>t<=0?0:a/Math.pow(4*Math.PI*D*t,1.5)*Math.exp(-r*r/(4*D*t));
export const nearIntegral=(a,r,t1,t2,D=T.D)=>a/(4*Math.PI*D*r)*(erfc(r/Math.sqrt(4*D*t2))-(t1>0?erfc(r/Math.sqrt(4*D*t1)):0));
export const quantum=(fill=1)=>T.q0*fill*T.cmol/T.alpha;
export const screening=(dat=1)=>Math.sqrt(T.D*T.km/(T.vmax*dat));
// Radius inside which the peak of one quantum exceeds a concentration, with first-order uptake Vmax/Km (an overestimate of uptake above Km, so a lower bound on the radius).
export function radius(level,dat=1,fill=1){const a=quantum(fill),k=T.vmax*dat/T.km;let lo=.01,hi=60;const peak=r=>{let b=0;for(let t=r*r/(6*T.D)/20;t<r*r/T.D+1e-4;t*=1.05)b=Math.max(b,near(a,r,t)*Math.exp(-k*t));return b;};for(let i=0;i<50;i++){const m=Math.sqrt(lo*hi);if(peak(m)>level)lo=m;else hi=m;}return lo;}

export function grid(n=20){const N=n*n*n,xp=new Int32Array(n),xm=new Int32Array(n);for(let i=0;i<n;i++){xp[i]=(i+1)%n;xm[i]=(i+n-1)%n;}return {n,N,dx:T.L/n,c:new Float64Array(N),w:new Float64Array(N),xp,xm};}
const wrap=d=>d-T.L*Math.round(d/T.L);
export function diffuse(g,dt,vmax){const {n,c,w,xp,xm,dx}=g,a=T.D*dt/(dx*dx),n2=n*n;
 for(let z=0;z<n;z++)for(let y=0;y<n;y++){const o=n*(y+n*z),yp=n*(xp[y]+n*z),ym=n*(xm[y]+n*z),zp=n*(y+n*xp[z]),zm=n*(y+n*xm[z]);
  for(let x=0;x<n;x++){const v=c[o+x];w[o+x]=v+a*(c[o+xp[x]]+c[o+xm[x]]+c[yp+x]+c[ym+x]+c[zp+x]+c[zm+x]-6*v);}}
 let removed=0;if(vmax>0)for(let i=0;i<g.N;i++){const v=w[i];w[i]=v-dt*vmax*v/(T.km+v);removed+=v-w[i];}
 g.c=w;g.w=c;return removed*dx**3;}
// Mass-conserving deposit of a Gaussian of variance s2 per axis centred at an arbitrary point.
export function deposit(g,p,amt,s2){const {n,dx,c}=g,m=Math.max(1,Math.ceil(4*Math.sqrt(s2)/dx)),ix=Math.floor(p[0]/dx),iy=Math.floor(p[1]/dx),iz=Math.floor(p[2]/dx),k=2*m+1,W=new Float64Array(k*k*k);let sum=0,j=0;
 for(let c2=-m;c2<=m;c2++)for(let b=-m;b<=m;b++)for(let a=-m;a<=m;a++){const X=(ix+a+.5)*dx-p[0],Y=(iy+b+.5)*dx-p[1],Z=(iz+c2+.5)*dx-p[2];sum+=W[j++]=s2>0?Math.exp(-(X*X+Y*Y+Z*Z)/(2*s2)):(a||b||c2?0:1);}
 const f=amt/(sum*dx*dx*dx),md=i=>((i%n)+n)%n;j=0;
 for(let c2=-m;c2<=m;c2++)for(let b=-m;b<=m;b++)for(let a=-m;a<=m;a++)c[md(ix+a)+n*(md(iy+b)+n*md(iz+c2))]+=f*W[j++];}
export function sample(g,p){const {n,dx,c}=g,f=q=>{const u=q/dx-.5,i=Math.floor(u);return [((i%n)+n)%n,(((i+1)%n)+n)%n,u-i];},[x0,x1,fx]=f(p[0]),[y0,y1,fy]=f(p[1]),[z0,z1,fz]=f(p[2]),at=(x,y,z)=>c[x+n*(y+n*z)];
 return (1-fz)*((1-fy)*((1-fx)*at(x0,y0,z0)+fx*at(x1,y0,z0))+fy*((1-fx)*at(x0,y1,z0)+fx*at(x1,y1,z0)))+fz*((1-fy)*((1-fx)*at(x0,y0,z1)+fx*at(x1,y0,z1))+fy*((1-fx)*at(x0,y1,z1)+fx*at(x1,y1,z1)));}
const dist=(a,b)=>Math.hypot(wrap(a[0]-b[0]),wrap(a[1]-b[1]),wrap(a[2]-b[2]));

// One trial. The target hotspot sits at the cube centre; a glutamate tag arrives at `warm`, a population burst `delay` later.
export const probeRadii={T:[.2,.5,1],OT:[2,4,8]};
// Tagged neighbours on the target's dendrite: the 1st, 2nd and 3rd spine along a straight line through the 0.5 µm target, `spacing` apart.
export const neighbours=[1,2,3];
export function trial(params={},opts={}){
 const p={...tissueDefaults,...params},R=rng(p.seed*7919+13),g=grid(p.n),dt=opts.dt||(p.n<=20?4e-4:p.n<=26?2.5e-4:1.25e-4),vmax=T.vmax*p.dat*p.uptake,amt=quantum(p.fill),span=opts.single?p.window:Math.max(p.window,p.delay+(p.burstN-1)/p.burstHz+.5),steps=Math.round((p.warm+span)/dt),hand=Math.ceil(Math.max(T.handoff,(1.5*g.dx)**2/(2*T.D))/dt-1e-9),s2=2*T.D*hand*dt;
 const nv=Math.round(T.rho*T.L**3),na=Math.round(nv*T.active),ctr=[T.L/2,T.L/2,T.L/2],sites=[ctr];for(let i=1;i<na;i++)sites.push([R()*T.L,R()*T.L,R()*T.L]);
 // Tonic level from release rate = saturable uptake, as the starting field. Near or past DAT saturation there is no steady state; the start is capped at 20 Km·rate/Vmax so it never falls as DAT weakens.
 const pr=Math.min(1,T.pr*p.rel),rate=na/T.L**3*pr*amt*p.tonicHz,c0=opts.exchange?opts.exchange.ecs:(vmax>0?T.km*rate/Math.max(vmax-rate,.05*vmax):0);g.c.fill(opts.empty?0:c0);
 const dir=()=>{const z=2*R()-1,a=2*Math.PI*R(),s=Math.sqrt(1-z*z);return [s*Math.cos(a),s*Math.sin(a),z];};
 const probes=[...probeRadii.T.map(r=>['T',r]),...probeRadii.OT.map(r=>['OT',r])].map(([kind,r])=>{const d=dir();return {kind,r,x:ctr.map((v,i)=>v+r*d[i]),b1:0,b2:0,base1:0,dw:0,un:0,peak:0,peakB:0};});
 // The dendrite direction has its own random stream, so the probes above and every release are the same with or without the neighbours.
 {const RN=rng(p.seed*7919+577),z=2*RN()-1,a=2*Math.PI*RN(),h=Math.sqrt(1-z*z),u=[h*Math.cos(a),h*Math.sin(a),z],t=probes[1].x;
  for(const k of neighbours){const x=t.map((v,i)=>v+k*p.spacing*u[i]);probes.push({kind:'NB',r:k,x,site:Math.hypot(...x.map((v,i)=>v-ctr[i])),b1:0,b2:0,base1:0,dw:0,un:0,peak:0,peakB:0});}}
 const cloud=opts.cloud===0?[]:Array.from({length:opts.cloud||200},()=>[R()*T.L,R()*T.L,R()*T.L]),samples=[],before=[];
 // Spike times (in steps) per site: regular tonic firing with a random phase, plus the burst.
 const ev=Array.from({length:steps+1},()=>null),push=(k,i,burst=false)=>k>=0&&k<steps&&!!(ev[k]||(ev[k]=[])).push({i,burst}),tb=p.warm+p.delay;let hit=0,released=0;
 // Tonic and burst draws use their own streams, so a longer run or a different burst leaves earlier tonic releases unchanged.
 const RB=rng(p.seed*7919+101);
 if(!opts.single)for(let i=0;i<na;i++){const RT=rng(p.seed*7919+1009*(i+2));if(p.tonicHz>0)for(let t=RT()/p.tonicHz;t<p.warm+span;t+=1/p.tonicHz)if(RT()<pr)push(Math.round(t/dt),i);
  const on=RB()<p.sync;for(let j=0;j<Math.max(10,p.burstN);j++)if(RB()<pr&&on&&j<p.burstN&&push(Math.round((tb+j/p.burstHz)/dt),i,true)&&i===0)hit++;}
 else push(0,0);
 const kon1=p.koff1/T.kd1,kon2=p.koff2/T.kd2,b0=c0/(c0+T.kd1);for(const q of probes){q.b1=b0;q.b2=c0/(c0+T.kd2);}
 let emitted=0,removed=0,fieldMass=(opts.empty?0:c0)*T.L**3,actualHits=0;
 const young=[],trace=[],rec=opts.record||Math.max(1,Math.round(.002/dt)),warmSteps=Math.round(p.warm/dt);let slice=null,sliceAt=opts.sliceAt??Math.round((tb+(p.burstN-1)/p.burstHz)/dt)+hand+1,baseN=0;
 const bind=(b,kon,koff,c)=>{const k=kon*c+koff,eq=kon*c/k;return eq+(b-eq)*Math.exp(-k*dt);};
 for(let k=0;k<steps;k++){
  const q=ev[k]&&opts.exchange?opts.exchange.release(p.fill,ev[k].length):amt;
  if(ev[k])for(const {i,burst} of ev[k]){const a=q;if(opts.exchange&&a<=0)continue;released++;emitted+=a;fieldMass+=a;if(i===0&&burst)actualHits++;
   if(p.hybrid)young.push({x:sites[i],k,amt:a});else deposit(g,sites[i],a,0);}
  const taken=diffuse(g,dt,vmax);removed+=taken;fieldMass-=taken;opts.exchange?.advance(dt,taken,fieldMass/T.L**3);const t=(k+1)*dt;
  for(const q of probes){let avg=sample(g,q.x),pk=avg;for(const y of young){const r=dist(q.x,y.x),a1=(k-y.k)*dt,a2=a1+dt,ts=r*r/(6*T.D);avg+=nearIntegral(y.amt,r,a1,a2)/dt;pk+=near(y.amt,r,ts>a1&&ts<=a2?ts:a2);}
   q.b1=bind(q.b1,kon1,p.koff1,avg);q.b2=bind(q.b2,kon2,p.koff2,avg);q.cavg=avg;if(pk>q.peak)q.peak=pk;
   if(k<warmSteps){q.base1+=q.b1;}else{const e=Math.exp(-(t-p.warm)/T.tauE)*dt,x=q.b1-q.base1/warmSteps;q.dw+=e*x;q.un=Math.max(q.un,x);if(q.b1>q.peakB)q.peakB=q.b1;}}
  for(let j=young.length-1;j>=0;j--)if(k+1-young[j].k>=hand){deposit(g,young[j].x,young[j].amt,s2);young.splice(j,1);}
  if(cloud.length&&k%4===0)for(const x of cloud){let c=sample(g,x);for(const y of young)c+=near(y.amt,dist(x,y.x),(k+1-y.k)*dt);(k<warmSteps?before:samples).push(c);}
  if(k%rec===0||opts.every){const row={t:+t.toFixed(5)};for(const q of probes){let c=sample(g,q.x);for(const y of young)c+=near(y.amt,dist(q.x,y.x),(k+1-y.k)*dt);row[q.kind+q.r]=c;row['b'+q.kind+q.r]=q.b1;}trace.push(row);}
  if(k===sliceAt){const z=Math.floor(g.n/2);slice=Array.from(g.c.subarray(z*g.n*g.n,(z+1)*g.n*g.n));}
 }
 opts.exchange?.finish();
 let total=0;for(let i=0;i<g.N;i++)total+=g.c[i];const qt=(a,f)=>a.length?a.sort((x,y)=>x-y)[Math.min(a.length-1,Math.floor(f*a.length))]:NaN;
 return {probes:probes.map(({kind,r,dw,un,peak,peakB,b1,base1,site})=>({kind,r,dw,un,peak,peakB,base:base1/warmSteps,...(kind==='NB'?{site}:{})})),trace,slice,n:g.n,dx:g.dx,dt,hit:opts.exchange?actualHits:hit,released,c0,sites:na,
  ...(opts.exchange?{exchange:{...opts.exchange.report(),initialE:(opts.empty?0:c0)*T.L**3*T.alpha/T.cmol,finalE:(total*g.dx**3+young.reduce((a,y)=>a+y.amt,0))*T.alpha/T.cmol,emitted:emitted*T.alpha/T.cmol,removed:removed*T.alpha/T.cmol,ecsResidual:((opts.empty?0:c0)*T.L**3+emitted-removed-total*g.dx**3-young.reduce((a,y)=>a+y.amt,0))*T.alpha/T.cmol}}:{}),
  handoff:hand*dt,mass:total*g.dx**3+young.reduce((a,y)=>a+y.amt,0),span,p50:qt(before,.5),p995:qt(samples,.995),grid:opts.keep?g:undefined};
}

const mean=a=>a.reduce((x,y)=>x+y,0)/(a.length||1),sem=a=>a.length<2?NaN:Math.sqrt(a.reduce((s,x)=>s+(x-mean(a))**2,0)/(a.length-1)/a.length);
// Plug-in mutual information (bits) between a binary label and a value split at the pooled median, with the Miller–Madow bias correction.
export function information(a,b){const all=[...a,...b].sort((x,y)=>x-y),m=all[Math.floor(all.length/2)],n=all.length,c=[[0,0],[0,0]];a.forEach(x=>c[0][+(x>=m)]++);b.forEach(x=>c[1][+(x>=m)]++);
 let I=0,cells=0;for(let i=0;i<2;i++)for(let j=0;j<2;j++){const pij=c[i][j]/n,pi=(c[i][0]+c[i][1])/n,pj=(c[0][j]+c[1][j])/n;if(pij>0){I+=pij*Math.log2(pij/(pi*pj));cells++;}}
 const used=[c[0][0]+c[0][1],c[1][0]+c[1][1],c[0][0]+c[1][0],c[0][1]+c[1][1]].filter(x=>x>0).length;return Math.max(0,I-(cells-used+1)/(2*n*Math.LN2));}
// Repeated trials at one DAT capacity: specificity contrast S = ΔW(target) − max(ΔW(untagged neighbour), ΔW(off-target tagged)).
export function experiment(params={},onProgress,options={}){
 const p={...tissueDefaults,...params},runs=[];for(let i=0;i<p.trials;i++){runs.push(trial({...p,seed:p.seed+i},{cloud:120,exchange:options.exchangeFactory?.()}));onProgress?.(i+1,p.trials);}
 const at=(r,kind,rad)=>r.probes.find(q=>q.kind===kind&&q.r===rad).dw,tgt=r=>mean(probeRadii.T.map(x=>at(r,'T',x)));
 // The untagged neighbour sits where the target does and has no eligibility, so its ΔW is zero by the AND rule; its false-positive signal is reported as D1 occupancy instead.
 const otMean=rs=>probeRadii.OT.map(x=>mean(rs.map(r=>at(r,'OT',x)))),all=otMean(runs),worst=probeRadii.OT[all.indexOf(Math.max(...all))],contrast=rs=>mean(rs.map(tgt))-Math.max(0,...otMean(rs));
 const S=runs.map(r=>tgt(r)-at(r,'OT',worst)),hits=runs.filter(r=>r.hit>0),da=options.exchangeFactory?mean(runs.map(r=>r.exchange.emitted)):mean(runs.map(r=>r.released))*T.q0*p.fill,
  // Reuptake ATP is charged on what DAT actually returns in two-way mode, and not at all without DAT.
  atp=options.exchangeFactory?da*ledger.atpPerDA+mean(runs.map(r=>r.exchange.returned))*ledger.atpPerDAT:da*(ledger.atpPerDA+(p.dat>0?ledger.atpPerDAT:0));
 const nb=rs=>neighbours.map(k=>mean(rs.map(r=>at(r,'NB',k))));
 const ex=hits[0]||runs[0],radiusFill=p.fill*(options.exchangeFactory?runs[0].exchange.initialFill:1);
 return {params:p,...(options.exchangeFactory?{exchange:{trials:runs.map(r=>r.exchange)}}:{}),trials:p.trials,S:contrast(runs),Ssem:sem(S),Shit:hits.length?contrast(hits):NaN,worst,hitFraction:hits.length/runs.length,
  // Same contrast against tagged spines at the measured spacing along the target's dendrite, in place of the fixed 2, 4 and 8 µm.
  spacing:p.spacing,dwNB:nb(runs),SNB:mean(runs.map(tgt))-Math.max(0,...nb(runs)),SNBhit:hits.length?mean(hits.map(tgt))-Math.max(0,...nb(hits)):NaN,siteNB:neighbours.map(k=>mean(runs.map(r=>r.probes.find(q=>q.kind==='NB'&&q.r===k).site))),
  dwT:probeRadii.T.map(x=>mean(runs.map(r=>at(r,'T',x)))),dwOT:probeRadii.OT.map(x=>mean(runs.map(r=>at(r,'OT',x)))),
  unD1:mean(runs.map(r=>mean(r.probes.filter(q=>q.kind==='T').map(q=>q.un)))),peakT:probeRadii.T.map(x=>mean(runs.map(r=>r.probes.find(q=>q.kind==='T'&&q.r===x).peak))),
  info:information(runs.flatMap(r=>probeRadii.T.map(x=>at(r,'T',x))),runs.flatMap(r=>probeRadii.OT.map(x=>at(r,'OT',x)))),
  da,atp,perDA:da?contrast(runs)/da:NaN,perATP:da?contrast(runs)/atp:NaN,atpPer:da?atp/da:NaN,tonic:mean(runs.map(r=>r.p50)),ratio:mean(runs.map(r=>r.p50))>0?mean(runs.map(r=>r.p995))/mean(runs.map(r=>r.p50)):NaN,span:runs[0].span,c0:runs[0].c0,
  screening:screening(p.dat),rD1:radius(T.kd1,p.dat,radiusFill),rD2:radius(T.kd2,p.dat,radiusFill),handoff:runs[0].handoff,example:{trace:ex.trace,slice:ex.slice,n:ex.n,dx:ex.dx,hit:ex.hit},dt:runs[0].dt,dx:runs[0].dx,sites:runs[0].sites};
}
export const datSweep=[.5,1,2];

// One-way link from a neuron run (model.js simulate) to the tissue cube: what the terminal can release, and what that neuron state costs.
export function fromNeuron(run,base){
 // State at the end of the challenge (last sample not after it); callers pass runs without recovery so that sample is exact. With two-pool vesicles only the releasable pool counts.
 const end=r=>r.series.filter(m=>m.t<=run.params.duration+1e-6).at(-1)||r.series[0],k=run.params.vesicle==='two'?'vr':'v',sum=r=>r.flux.atpVmat+r.flux.atpDat+r.flux.atpCa+r.flux.atpGsh+r.flux.atpMaint,a=end(run),b=end(base);
 return {fill:b[k]>0?Math.max(0,a[k]/b[k]):0,pool:k==='vr'?'releasable':'total',rel:run.params.release,tonicHz:run.params.firing==='burst'?run.firing.tonic:run.firing.rate,structure:a.x??1,damage:a.b,damageQ:a.bq,damageDopal:a.bl,damageRatio:a.b/b.b,atpRatio:run.params.ledger&&sum(base)>0?sum(run)/sum(base):NaN};
}
