// Reduced postsynaptic signaling model of one MSN spine: dopamine and calcium converge on cAMP/PKA, DARPP-32, PP1 and CaMKII,
// which set AMPA receptor phosphorylation and synaptic weight. Topology and the constants marked "published" follow
// Urakubo et al. (2020, S1 Appendix); the DARPP-32 Thr75 loop follows Nakano et al. (2010); the rest is a reduction of ours.
// Units: µM, s. Fractions are dimensionless.
import {K,spikesBetween,weightedSpikes,settled,defaults,d2State,d2Step,d2Gain} from './model.js';
import {spines} from './spines.js';
export const S={
 // published (Urakubo 2020 Tables A, D-G)
 d32:50,pp1:2,ck:40,kAC:4,ecPKA:2,kT34:5,kmT34:2.4,kT34dp:.5,kmT34dp:1.6,kdD32:.005,kT286dp:10,kmT286dp:10,kdCKCaM:.2,caPair:2,caSpike:.4,
 // assumed in this reduction
 caRest:.05,tauCa:.08,jPair:1.4,jPre:.25,jPost:.3,kCaM:1,nCaM:4,camPool:2,ac5:.07,synth:6,pde:1.5,pkaOn:2,pkaOff:15,pkaC:1,pp2b:1,pp2bBasal:.2,
 kCdk5:.01,kPP2A:.01,inh75:3,kAuto:6,k831:2,k831dp:.5,k845:4,k845dp:.2,kLTP:.08,kLTD:.15,wMax:2,wMin:.5,kEcb:.15,kG:.1,gainD1:3,synthD1:4,theta:.3,tauD1:.1,tauD2:2,ecbCa:.3,rgs:.005,tauGlu:.2,
 // assumed consolidation layer (optional): the induced change is labile and relaxes to a stable weight; a decaying tag set by induction lets the stable weight capture it
 tauLab:600,tauTag:1800,kTag:.05,kCons:1/600,
};
// Named interactions: [from, to, kind, detail, basis]. kind: act, inh, phos, dephos, bind, make, break.
export const interactions=[
 ['DA','D1R','bind','Half-occupancy 1 µM (D1 MSN)','Dreyer 2010'],['DA','D2R','bind','Half-occupancy 10 nM (D2 MSN)','Dreyer 2010'],
 ['D1R','Golf','act','GDP/GTP exchange on Gαolf','Urakubo 2020'],['D2R','Gi/o','act','GDP/GTP exchange on Gαi/o','Urakubo 2020'],['A2AR','Golf','act','Adenosine tone; A2A is taken as fully bound (D2 MSN)','Urakubo 2020'],
 ['Golf','AC5','act','Gαolf-GTP binds and activates AC5','Urakubo 2020'],['Golf','AC1','act','Gαolf-GTP binds AC1, Kd about 0.1 µM','Urakubo 2020'],['Gi/o','AC1','inh','Gαi-GTP binds AC1, Kd about 0.05 µM (D2 MSN)','Urakubo 2020'],
 ['Glu','NMDAR','bind','Presynaptic glutamate opens NMDA receptors','Urakubo 2020'],['Glu','mGluR5','bind','Group I mGluR, Gq-coupled','Lerner & Kreitzer 2012'],
 ['NMDAR','Ca','make','Paired input raises spine Ca²⁺ to about 2 µM','Urakubo 2020'],['Cav1','Ca','make','Three action potentials raise spine Ca²⁺ to about 0.4 µM','Urakubo 2020'],
 ['Ca','CaM','bind','Four Ca²⁺ per calmodulin; reduced here to a Hill function','Faas 2011 via Urakubo 2020'],
 ['CaM','AC1','act','Ca²⁺/CaM primes AC1 with a 4 s⁻¹ two-step latency','Urakubo 2020'],['CaM','CaMKII','bind','Kd 0.2 µM; Thr286 phosphorylation traps calmodulin','Urakubo 2020'],['CaM','PP2B','act','Ca²⁺/CaM activates calcineurin','Nakano 2010'],
 ['AC5','cAMP','make','ATP → cAMP','Urakubo 2020'],['AC1','cAMP','make','ATP → cAMP; coincidence of Ca²⁺/CaM and Gαolf','Urakubo 2020'],['PDE10A','cAMP','break','cAMP → AMP; high activity keeps the dopamine time window narrow','Yagishita 2014'],
 ['cAMP','PKA','act','Releases catalytic subunits; EC₅₀ about 2 µM, Hill 2','Urakubo 2020'],
 ['PKA','DARPP-32','phos','Thr34; kcat 5 s⁻¹, Km 2.4 µM','Urakubo 2020'],['PP2B','DARPP-32','dephos','Thr34; kcat 0.5 s⁻¹, Km 1.6 µM','Urakubo 2020'],
 ['Cdk5','DARPP-32','phos','Thr75; pThr75-DARPP-32 inhibits PKA','Nakano 2010'],['PP2A','DARPP-32','dephos','Thr75; PP2A is stimulated by PKA and Ca²⁺','Nakano 2010'],['DARPP-32','PKA','inh','pThr75 form','Nakano 2010'],
 ['DARPP-32','PP1','inh','pThr34 form binds PP1 at nanomolar affinity','Urakubo 2020'],
 ['CaMKII','CaMKII','phos','Thr286 autophosphorylation between neighbouring subunits','Urakubo 2020'],['PP1','CaMKII','dephos','Thr286; kcat 10 s⁻¹, Km 10 µM','Urakubo 2020'],
 ['CaMKII','GluA1','phos','Ser831','Nakano 2010'],['PKA','GluA1','phos','Ser845','Nakano 2010'],['PP1','GluA1','dephos','Ser831 and Ser845','Nakano 2010'],['PP2B','GluA1','dephos','Ser845','Nakano 2010'],
 ['GluA1','AMPAR','act','Doubly phosphorylated GluA1 is inserted and held at the synapse (LTP); dephosphorylated GluA1 is removed (LTD)','Nakano 2010'],
 ['mGluR5','Gq','act','Gαq → PLCβ','Lerner & Kreitzer 2012'],['Ca','2-AG','act','Ca²⁺-dependent PLCβ/DAGLα','Lerner & Kreitzer 2012'],['Gq','2-AG','make','PLCβ → DAG → 2-AG by DAGLα','Lerner & Kreitzer 2012'],
 ['PKA','RGS4','act','PKA activates RGS4','Lerner & Kreitzer 2012'],['RGS4','Gq','inh','RGS4 shuts off Gαq, so D2 activation (low PKA) permits 2-AG release','Lerner & Kreitzer 2012'],
 ['2-AG','CB1','bind','Retrograde; presynaptic CB1 lowers glutamate release (LTD)','Lerner & Kreitzer 2012'],['CB1','Glu','inh','Lower release probability','Lerner & Kreitzer 2012'],
];
// Cortical input patterns. Each event raises spine Ca²⁺; 'pair' trains start `delay` seconds before a dopamine burst onset (bursts start at even seconds).
export const inputs={none:'No cortical input',pre:'Presynaptic glutamate alone, 1 Hz',post:'MSN action potentials alone, 1 Hz',pair:'Pre–post pairing trains, 10 Hz for 1 s, every 10 s'};
export function events(kind,delay=.6,duration=130){
 const ev=[];if(kind==='none')return ev;
 if(kind==='pair'){for(let s=10;s+1<duration-20;s+=10)for(let i=0;i<10;i++)ev.push([s-delay+i*.1,S.jPair,1]);}
 else for(let t=10;t<duration-20;t+=1)ev.push([t,kind==='pre'?S.jPre:S.jPost,kind==='pre'?1:0]);
 return ev;
}
// Spine geometry. Rows of spines.js are measured necks and heads with the Ca²⁺ decay time and escape fraction that the buffered diffusion-and-pump
// model of InquilineKea/spine-neck-tortuosity computed for each. The reference spine has the median decay time and head volume of the mouse sample
// and reproduces the calibrated Ca²⁺ transient (S.tauCa, S.jPair); other spines scale from it: decay time by the computed ratio, and the rise per
// event by (reference volume / head volume)^entry. entry = 1: the same Ca²⁺ entry in every spine (that repository's fixed synapse);
// entry proportional to head surface gives exponent 1/3, and entry proportional to head volume gives 0. Neck resistance uses that repository's hypothetical ρ = 1.5 Ω·m.
const median=a=>{const b=[...a].sort((x,y)=>x-y),n=b.length;return n%2?b[n>>1]:(b[n/2-1]+b[n/2])/2;},headVol=d=>Math.PI*d*d*d/6e9;
export const spineRef={decay:median(spines.microns.map(r=>r[6])),vol:median(spines.microns.map(r=>headVol(r[5]))),rho:1.5};
export const entries=[[1,'Same Ca²⁺ entry in every spine'],[1/3,'Ca²⁺ entry proportional to head surface'],[0,'Ca²⁺ entry proportional to head volume']];
export function spineOf([L,dMean,dMin,tort,q,dHead,decay,escape],entry=1){const vol=headVol(dHead);
 return {L,dMean,dMin,tort,dHead,vol,decay,escape,rNeck:spineRef.rho*q,tau:S.tauCa*decay/spineRef.decay,gain:Math.pow(spineRef.vol/vol,entry)};}
// Measured spines of one sample ('microns' mouse visual cortex or 'h01' human temporal cortex), ordered by the Ca²⁺ dose one event leaves in the head (rise × decay time).
export const spineSet=(k,entry=1)=>spines[k].map(r=>spineOf(r,entry)).sort((a,b)=>a.gain*a.tau-b.gain*b.tau);
const hill=(x,k,n)=>{const a=Math.pow(x,n);return a/(a+Math.pow(k,n));};
// Free PP1 when pThr34-DARPP-32 (p34) binds it tightly.
const freePP1=p34=>{const b=S.pp1-p34-S.kdD32;return (b+Math.sqrt(b*b+4*S.kdD32*S.pp1))/2;};
// train: spike train of the challenge firing pattern, used from 0 to p.duration; rest: pacemaker train, used before and after, as in the spatial model.
// p: experiment parameters; v, e0: vesicular store and extracellular dopamine before the challenge.
export function signaling({type='d1',input='pair',delay=.6,duration=130,train,rest:pace=train,p,v=K.vref,e0=.017,record=.05,settle=true,spine,consolidate=false,tail=0,tailRecord=5}){
 // spine: output of spineOf. It sets how fast Ca²⁺ leaves the head and, through head volume, how far each event raises it. Without it Ca²⁺ is one pool with decay time S.tauCa.
 const tauCa=spine?spine.tau:S.tauCa,gain=spine?spine.gain:1,dt=.001,ev=events(input,delay,duration),rows=[];
 // Before the challenge the spine sees reference reuptake and release, as the spatial model's pre-equilibration does.
 const uptake=t=>K.vmaxStr*(t<0?defaults:p).dat,jump=t=>(p.rundown?K.fRest:K.fRel)*(t<0?defaults:p).release*v/K.alphaStr,dep=pace?settled(pace).dep.slice():new Float64Array(2),br=d2State(e0),brake=p.rundown&&p.d2;
 let s={e:e0,ca:S.caRest,glu:0,s1:0,s2:0,camp:0,c:0,p34:0,f75:S.kCdk5/(S.kCdk5+S.kPP2A),p:0,s831:0,s845:0,w:1,wpre:1,ws:1,z:0,r1:e0/(e0+K.d1),r2:e0/(e0+K.d2)},rest=null,ie=0;
 const step=(j,live)=>{
  // Step edges are j·dt and (j+1)·dt so that consecutive steps share an edge and each spike is counted once.
  const t=j*dt,vm=uptake(t),tr=t>=0&&t<p.duration?train:pace;if(tr)s.e+=jump(t)*(p.rundown?weightedSpikes(tr,t,(j+1)*dt,dep)*(brake?d2Gain(br[1]):1):spikesBetween(tr,t,(j+1)*dt));if(brake)d2Step(br,s.e,dt);
  if(live){while(ie<ev.length&&ev[ie][0]<t+dt){s.ca+=gain*ev[ie][1];s.glu+=ev[ie][2];ie++;}}
  s.e=Math.max(0,s.e-dt*(vm*s.e/(K.kmStr+s.e)+K.kNs*s.e));s.ca+=dt*(S.caRest-s.ca)/tauCa;s.glu-=dt*s.glu/S.tauGlu;
  const x=hill(s.ca,S.kCaM,S.nCaM),cam=S.camPool*x,d1=s.e/(s.e+K.d1),d2=s.e/(s.e+K.d2);
  s.s1+=dt*S.kAC*(x-s.s1);s.s2+=dt*S.kAC*(s.s1-s.s2);
  s.r1+=dt*(d1-s.r1)/S.tauD1;s.r2+=dt*(d2-s.r2)/S.tauD2;
  const d1m=type==='d1',golf=d1m?Math.min(1,S.gainD1*s.r1):1,gi=d1m?0:s.r2/(s.r2+S.kG),ac1=s.s2*golf*(1-gi),ac5=S.ac5*golf*(1-gi);
  s.camp+=dt*(S.synth*(d1m?S.synthD1:1)*(ac1+ac5)-S.pde*s.camp);
  const cinf=hill(s.camp,S.ecPKA,2);s.c+=dt*(cinf-s.c)/(cinf>s.c?S.pkaOn:S.pkaOff);
  const pka=S.pkaC*s.c/(1+S.inh75*s.f75),pp2b=S.pp2b*(S.pp2bBasal+(1-S.pp2bBasal)*x),d34=S.d32-s.p34;
  s.p34=Math.min(S.d32,Math.max(0,s.p34+dt*(S.kT34*pka*d34/(S.kmT34+d34)-S.kT34dp*pp2b*s.p34/(S.kmT34dp+s.p34))));
  s.f75+=dt*(S.kCdk5*(1-s.f75)-S.kPP2A*(1+4*s.c+2*x)*s.f75);
  const pp1=freePP1(s.p34),b=cam/(cam+S.kdCKCaM),act=s.p+(1-s.p)*b;
  s.p=Math.min(1,Math.max(0,s.p+dt*(S.kAuto*(1-s.p)*b*act-S.kT286dp*pp1*s.p/(S.kmT286dp+S.ck*s.p))));
  const pf=pp1/S.pp1;
  s.s831+=dt*(S.k831*act*(1-s.s831)-S.k831dp*pf*s.s831);s.s845+=dt*(S.k845*pka*(1-s.s845)-S.k845dp*(pf+pp2b)*s.s845);
  const ltp=s.s831*s.s845,ltd=x*pf*(1-s.s845),ecb=type==='d2'?s.glu/(1+s.glu)*hill(s.ca,S.ecbCa,2)/(1+pka/S.rgs):0;
  if(rest&&consolidate){const up=Math.max(0,ltp-rest.ltp-S.theta),down=Math.max(0,ltd-rest.ltd),gap=s.w-s.ws;
   s.z+=dt*(S.kTag*(up+down)*(1-s.z)-s.z/S.tauTag);s.ws+=dt*S.kCons*s.z*gap;s.w-=dt*gap/S.tauLab;}
  if(rest){s.w+=dt*(S.kLTP*Math.max(0,ltp-rest.ltp-S.theta)*(S.wMax-s.w)-S.kLTD*Math.max(0,ltd-rest.ltd)*(s.w-S.wMin));s.wpre-=dt*S.kEcb*ecb*(s.wpre-S.wMin);}
  return {x,d1:s.r1,d2:s.r2,ac1,pka,pp2b,pp1:pf,act,ltp,ltd,ecb};
 };
 // Settle under pacemaker firing without cortical input. The largest LTP and LTD drives that firing alone produces are the resting drives,
 // so only excursions beyond them change the weight.
 if(settle){const m={ltp:0,ltd:0};for(let j=-300000;j<0;j++){const o=step(j,false);if(j>=-60000){m.ltp=Math.max(m.ltp,o.ltp);m.ltd=Math.max(m.ltd,o.ltd);}}rest=m;}else rest={ltp:0,ltd:0};
 const every=Math.round(record/dt),n=Math.round(duration/dt),peak={ca:0,camp:0,pka:0,p34:0,act:0,ecb:0,e:0},avg={pka:0,act:0};
 for(let j=0;j<n;j++){const t=j*dt,o=step(j,true);
  peak.ca=Math.max(peak.ca,s.ca);peak.camp=Math.max(peak.camp,s.camp);peak.pka=Math.max(peak.pka,o.pka);peak.p34=Math.max(peak.p34,s.p34);peak.act=Math.max(peak.act,o.act);peak.ecb=Math.max(peak.ecb,o.ecb);peak.e=Math.max(peak.e,s.e);avg.pka+=o.pka/n;avg.act+=o.act/n;
  if(j%every===0)rows.push({t:+t.toFixed(3),da:s.e,ca:s.ca,camp:s.camp,pka:o.pka,p34:s.p34,pp1:o.pp1,p75:s.f75,ck:o.act,ckp:s.p,s831:s.s831,s845:s.s845,ecb:o.ecb,post:s.w,pre:s.wpre,w:s.w*s.wpre,d1:o.d1,d2:o.d2,ac1:o.ac1,pp2b:o.pp2b,cam:o.x});}
 // Tail: pacemaker dopamine and no cortical input after the protocol, to read what is left of the change.
 const end={post:s.w,stable:s.ws,tag:s.z},after=[];
 if(tail>0){const m=Math.round(tail/dt),ev2=Math.round(tailRecord/dt);for(let j=n;j<n+m;j++){const o=step(j,true);if((j-n+1)%ev2===0)after.push({t:(j+1-n)*dt,post:s.w,stable:s.ws,tag:s.z,pka:o.pka,ck:o.act,ckp:s.p,pre:s.wpre});}}
 const w=s.w*s.wpre;
 return {rows,peak,mean:avg,end,after,weight:w,post:s.w,pre:s.wpre,outcome:w>1.05?'LTP':w<.95?'LTD':'No lasting change',type,input,delay,spine};
}

// Readout for a paired protocol: acute kinase contrast against two controls, and what is left of the postsynaptic AMPA change 10 and 30 min after
// the last burst. Controls: the same cortical input under pacemaker firing, and the same firing without cortical input.
// The selected firing ends with the sidebar challenge, or with the protocol if that is shorter, so that the tail is a true post-burst window.
export function readout({minutes=[10,30],...args}){
 const dur=args.duration||130,run=o=>signaling({...args,...o,p:{...args.p,...(o.p||{}),duration:Math.min(args.p.duration,dur)},consolidate:true,tail:60*Math.max(...minutes),record:1});
 const sum=r=>({pkaPeak:r.peak.pka,pkaMean:r.mean.pka,ckPeak:r.peak.act,ckMean:r.mean.act,end:r.end.post,endStable:r.end.stable,tag:r.end.tag,
  at:minutes.map(m=>{const a=r.after.find(x=>x.t>=60*m-1e-6);return {minutes:m,post:a.post,stable:a.stable};}),after:r.after,
  retained:minutes.map(m=>{const a=r.after.find(x=>x.t>=60*m-1e-6);return Math.abs(r.end.post-1)>1e-3?(a.post-1)/(r.end.post-1):NaN;})});
 const test=sum(run({})),pace=sum(run({train:args.rest||args.train,p:{firing:'tonic'}})),noGlu=sum(run({input:'none'})),ratio=(a,b)=>b>0?a/b:NaN;
 return {minutes,test,pace,noGlu,contrast:{pkaFiring:ratio(test.pkaMean,pace.pkaMean),ckFiring:ratio(test.ckMean,pace.ckMean),pkaGlu:ratio(test.pkaMean,noGlu.pkaMean),ckGlu:ratio(test.ckMean,noGlu.ckMean)}};
}
