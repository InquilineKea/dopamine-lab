// Feature extraction for the dopamine-lab 150-compartment nigral neuron, following the protocols of Dufour et al. 2014 (eLife 3:e04059).
import {simulateNigra,nigraGeometry} from '../../src/nigra.js';
const CAP=nigraGeometry().cap;                 // pF; protocol unit is mA/cm2 = 1000 pA/pF
const pA=x=>x/CAP/1e3;
const run=(params,dur,prot,warm=1500)=>simulateNigra({duration:dur,warmup:warm,record:.1,params,protocol:t=>pA(prot(t))});
const V=r=>r.trace.map(x=>x.v);
function spikeTimes(v,from=0,to=v.length){const s=[];for(let i=Math.max(1,from);i<to;i++)if(v[i]>=-20&&v[i-1]<-20)s.push(i);return s;}
function spont(params){
 const r=run(params,5000,()=>0,3000),v=V(r),s=spikeTimes(v);const o={n:s.length};
 if(s.length<3){o.isi=NaN;o.vmean=v.slice(-10000).reduce((a,b)=>a+b)/10000;return o;}
 const isis=s.slice(1).map((x,i)=>(x-s[i])*1e-4);o.isi=isis.reduce((a,b)=>a+b)/isis.length;
 o.cv=100*Math.sqrt(isis.reduce((a,b)=>a+(b-o.isi)**2,0)/isis.length)/o.isi;
 // last complete spike: from the trough before it to the next spike
 const k=s[s.length-2],nx=s[s.length-1];let pk=k;while(v[pk+1]>v[pk])pk++;
 let dmax=0;for(let i=Math.max(1,k-200);i<pk;i++)dmax=Math.max(dmax,v[i+1]-v[i]);
 const prev=s[s.length-3];let th=k-1;for(let i=Math.max(1,k-3000,Math.round((prev+k)/2));i<pk;i++)if(v[i+1]-v[i]>=.05*dmax){th=i;break;}
 o.thr=v[th];o.amp=v[pk]-v[th];o.peak=v[pk];
 const half=v[th]+o.amp/2;let a=th,b=pk;while(v[a]<half)a++;while(v[b]>half)b++;o.hw=(b-a)*.1;
 let tr=pk;for(let i=pk;i<nx-50;i++)if(v[i]<v[tr])tr=i;o.ahp=v[th]-v[tr];
 const lo=v[th]+.1*o.amp,hi=v[th]+.9*o.amp;let r1=th,r2=th;while(v[r1]<lo)r1++;while(v[r2]<hi)r2++;o.rise=(v[r2]-v[r1])/((r2-r1)*.1||.1);
 let d1=pk,d2=pk;while(v[d1]>hi)d1++;while(v[d2]>lo)d2++;o.decay=(v[d2]-v[d1])/((d2-d1)*.1||.1);
 return o;
}
// Passive: hold the cell just silent, then a small extra hyperpolarizing step (<10 mV).
function passive(params){
 let lo=-200,hi=0;const silent=H=>{const v=V(run(params,2000,()=>H,500));return spikeTimes(v,10000).length===0;};
 if(!silent(lo))return {rin:NaN,tau:NaN,hold:NaN};
 if(silent(0))lo=0;else for(let i=0;i<4;i++){const m=(lo+hi)/2;if(silent(m))lo=m;else hi=m;}
 const H=lo-10,dI=-15,v=V(run(params,4000,t=>t<3000?H:H+dI,500));
 const v0=v[29990],v1=v[39990],dv=v1-v0;let i=30000;while(i<40000&&(v[i]-v0)/dv<1-Math.exp(-1))i++;
 return {rin:dv/dI*1e3,tau:(i-30000)*.1,hold:H,vhold:v0,dv};
}
// Sag: 1 s hyperpolarizing pulse sized to end at -85 mV; rebound delay to the first spike after it.
function sag(params){
 const one=I=>{const v=V(run(params,5000,t=>t>=500&&t<1500?I:0,2000));let mn=5000;for(let i=5000;i<15000;i++)if(v[i]<v[mn])mn=i;
  const s=spikeTimes(v,15000);return {end:v[14990],sag:v[14990]-v[mn],reb:s.length?(s[0]-15000)*.1:NaN,I};};
 let a=one(-100),b=one(-200);
 for(let i=0;i<3&&Math.abs(b.end+85)>.5;i++){const I=Math.max(-1500,Math.min(-5,b.I+(-85-b.end)*(b.I-a.I)/((b.end-a.end)||1e-9)));a=b;b=one(I);}
 return b;
}
// Gain: 1 s depolarizing pulses; frequency of the first three and last three spikes; slope in Hz per 100 pA.
function gain(params,amps=[40,80,120]){
 const pts=amps.map(I=>{const v=V(run(params,1100,t=>t>=100?I:0,2000)),s=spikeTimes(v,1000);
  if(s.length<4||(11000-s[s.length-1])*.1>2.5*(s[s.length-1]-s[s.length-2])*.1)return {I,fs:NaN,fe:NaN,n:s.length};
  return {I,n:s.length,fs:2e4/(s[2]-s[0]),fe:2e4/(s[s.length-1]-s[s.length-3])};});
 const ok=pts.filter(p=>isFinite(p.fs));const slope=k=>{if(ok.length<2)return NaN;const mx=ok.reduce((a,p)=>a+p.I,0)/ok.length,my=ok.reduce((a,p)=>a+p[k],0)/ok.length;
  return 100*ok.reduce((a,p)=>a+(p.I-mx)*(p[k]-my),0)/ok.reduce((a,p)=>a+(p.I-mx)**2,0);};
 return {gs:slope('fs'),ge:slope('fe'),pts};
}
// Axon must follow the soma: dopamine-lab's burst protocol (171 pA for 300 ms every 2 s) and sustained 60 and 150 pA. Returns excess axonal spikes per second
// and the axonal rate during the burst protocol.
function follow(params){let ex=0,br=NaN;for(const [k,pr] of [['b',t=>(t%2000)<300?171:0],['s',()=>60],['h',()=>150]]){const r=simulateNigra({duration:4000,warmup:2000,params,protocol:t=>pA(pr(t))});
  ex+=Math.max(0,r.spikes.length-r.soma.length-1)/4;if(k==='b')br=r.spikes.length/4;}return {ex,br};}
export function features(params){const s=spont(params),p=passive(params),g=sag(params),f=gain(params);const w=follow(params);
 return {isi:s.isi,cv:s.cv,thr:s.thr,amp:s.amp,hw:s.hw,ahp:s.ahp,rise:s.rise,decay:s.decay,peak:s.peak,rin:p.rin,tau:p.tau,cm:p.tau/p.rin*1e3,hold:p.hold,vhold:p.vhold,
  sag:g.sag,reb:g.reb,sagI:g.I,sagEnd:g.end,gs:f.gs,ge:f.ge,sfa:f.gs/f.ge,ex:w.ex,br:w.br,pts:f.pts};}
export {CAP,run,V,spikeTimes};
if(process.argv[1].endsWith('feat.mjs')&&process.argv[3]==='q'){let o;try{o=features(JSON.parse(process.argv[2]));}catch(e){o={err:String(e)};}delete o.pts;console.log(JSON.stringify(o));}
else if(process.argv[1].endsWith('feat.mjs')){const t=Date.now();const p=process.argv[2]?JSON.parse(process.argv[2]):undefined;console.log(JSON.stringify(features(p),null,1));console.log('cap',CAP,'sec',(Date.now()-t)/1e3);}
