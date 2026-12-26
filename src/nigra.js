// Multi-compartment SNc dopamine neuron, ported from nigra.js and channels.js of InquilineKea/sampledopamineneuron (commit 3b3e37e).
// Morphology: the reconstructed mouse SNc neuron of Meza et al. (2018), ModelDB 235320, with its axon arising from a dendrite; 150 compartments,
// 1 µF/cm², 150 Ω·cm. Channels: that repository's effective channel families (Boltzmann steady states with voltage-dependent relaxation), which are
// NOT the fitted kinetics of Meza et al.: fast Na⁺, delayed-rectifier and A-type K⁺, L-type Ca²⁺, SK, HCN, a Na⁺ leak that sets the pacemaker, and a
// D2-autoreceptor GIRK conductance driven by the cell's own somatic spikes. Axonal compartments carry only Na⁺ and delayed-rectifier K⁺.
// Units: mV, ms, pF, nS per pF, pA. Implicit (backward Euler) cable step of 0.1 ms with a tree solve; gates use exact relaxation fractions.
import {nigraTrace} from './nigraTrace.js';
const DT=.1,sig=z=>1/(1+Math.exp(-z)),rate=tau=>1-Math.exp(-DT/tau);
const NT=2601,T={};for(const k of ['m','ais','h','hRate','k','kRate','a','b','bRate','l','hcn'])T[k]=new Float64Array(NT);
for(let i=0;i<NT;i++){const v=i/10-140;T.m[i]=sig((v+32)/5.5);T.ais[i]=sig((v+38)/5.5);T.h[i]=sig(-(v+52)/5.8);T.hRate[i]=rate(.65+4.5*sig(-(v+42)/6));
 T.k[i]=sig((v+23)/7.5);T.kRate[i]=rate(1.25+3*sig(-(v+32)/8));T.a[i]=sig((v+43)/8);T.b[i]=sig(-(v+72)/6);T.bRate[i]=rate(18+42*sig(-(v+50)/8));T.l[i]=sig((v+38)/6);T.hcn[i]=sig(-(v+82)/7);}
const idx=v=>Math.max(0,Math.min(NT-1,Math.round(1400+10*v)));
let geometry;
// Sections follow the traced paths; long paths are split at traced points after 70 µm (40 µm in the axon). Axial resistance and membrane area are integrated along each taper.
export function nigraGeometry(){
 if(geometry)return geometry;
 const sections=[],ends=[];let volume=0;
 nigraTrace.paths.forEach((path,branch)=>{
  let start=0,length=0,resistance=0,area=0,vol=0,parent=ends[nigraTrace.parents[branch]]??-1;
  for(let j=1;j<path.length;j++){
   const a=path[j-1],b=path[j],d=Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
   length+=d;area+=Math.PI*d*(a[3]+b[3])/2;resistance+=d/(523.6*a[3]*b[3]);{const dv=Math.PI*d*(a[3]*a[3]+a[3]*b[3]+b[3]*b[3])/12;volume+=dv;vol+=dv;}
   if(j!==path.length-1&&(branch===0||length<(branch===59?40:70)))continue;
   if(!length)continue;
   const link=parent<0?0:2/(resistance+sections[parent].resistance);
   sections.push({branch,parent,link,resistance,length,volume:vol,cap:area*.01,dist:parent<0?0:sections[parent].dist+sections[parent].length/2+length/2,points:path.slice(start,j+1)});
   parent=sections.length-1;start=j;length=area=resistance=vol=0;
  }
  ends.push(parent);
 });
 let distal=0;sections.forEach((s,i)=>{if(s.branch<58&&s.dist>sections[distal].dist)distal=i;});
 const cap=sections.reduce((a,s)=>a+s.cap,0);
 geometry={sections,ais:ends[58],axon:ends[59],distal,cap,volume,n:sections.length};
 return geometry;
}
// protocol(tMs) returns injected current density in mA/cm² as for the one-compartment model; it is converted to a somatic current in pA with the
// whole-cell capacitance (1 µA/cm² at 1 µF/cm² = 1 pA/pF). d2: gain of the D2-autoreceptor feedback (0 removes it). Spikes are the times (s) at which
// the distal axon compartment crosses −5 mV; soma holds the somatic crossings.
// profile: also return, per compartment, the mean ATP needed to extrude Na⁺ entry (µM/s of that compartment's volume), mean Ca²⁺ signal (model units;
// axonal compartments carry no Ca²⁺ channel and report 0) and the rate of upward −5 mV crossings (Hz).
export function simulateNigra({duration=1000,protocol=()=>0,record=0,warmup=3000,d2:d2gain=1,profile=false}={}){
 const G=nigraGeometry(),n=G.n,S=G.sections,F=()=>new Float64Array(n);
 const v=F().fill(-63),m=F(),h=F(),k=F(),a=F(),b=F(),l=F(),hc=F(),ca=F().fill(.12),g=F(),rhs=F(),last=F().fill(-1e4),gn=F(),gl=F(),cap=F(),link=F(),par=new Int32Array(n),ax=new Uint8Array(n);
 const i0=idx(-63);for(let i=0;i<n;i++){m[i]=T.m[i0];h[i]=T.h[i0];k[i]=T.k[i0];a[i]=T.a[i0];b[i]=T.b[i0];l[i]=T.l[i0];hc[i]=T.hcn[i0];cap[i]=S[i].cap;link[i]=S[i].link;par[i]=S[i].parent;ax[i]=S[i].branch>=58?1:0;}
 const spikes=[],soma=[],trace=[],steps=Math.round((duration+warmup)/DT),recEvery=record?Math.max(1,Math.round(record/DT)):0;
 let localDA=0,d2=0,naCharge=0;const naSec=profile?F():null,caSec=profile?F():null,hits=profile?F():null,lastAny=profile?F().fill(-1e4):null;
 for(let j=0;j<steps;j++){
  const t=j*DT-warmup;
  if(j%10===0){localDA*=.995;d2+=(d2gain*localDA/(2+localDA)-d2)/140;}
  const girk=.027*d2,leakNa=.021*(1-.25*d2),count=t>=0;
  for(let i=0;i<n;i++){
   const x=idx(v[i]),vi=v[i],c=cap[i];
   m[i]+=((ax[i]?T.ais[x]:T.m[x])-m[i])*.7135;h[i]+=(T.h[x]-h[i])*T.hRate[x];k[i]+=(T.k[x]-k[i])*T.kRate[x];
   const k2=k[i]*k[i];
   if(ax[i]){
    const na=90*m[i]*m[i]*m[i]*h[i],gK=38*k2*k2;
    gn[i]=c*na;
    g[i]=c*(1/DT+.034+na+gK)+link[i];rhs[i]=c*(vi/DT-.034*67+55*na-90*gK);
   }else{
    a[i]+=(T.a[x]-a[i])*.1175;b[i]+=(T.b[x]-b[i])*T.bRate[x];l[i]+=(T.l[x]-l[i])*.0645;hc[i]+=(T.hcn[x]-hc[i])*.00067;
    const na=28*m[i]*m[i]*m[i]*h[i],c3=ca[i]*ca[i]*ca[i],gK=18*k2*k2+1.1*a[i]*a[i]*a[i]*b[i]+.14*c3/(.015625+c3)+girk,gca=.045*l[i]*l[i],ih=.025*hc[i];
    gn[i]=c*na;gl[i]=c*leakNa;
    ca[i]+=DT*(gca*(115-vi)*.019-ca[i]/95);
    g[i]=c*(1/DT+.034+na+gK+gca+ih+leakNa)+link[i];rhs[i]=c*(vi/DT-.034*67+55*na-90*gK+115*gca-35*ih);
   }
  }
  rhs[0]+=(t>=0?protocol(t):0)*1e3*G.cap;
  for(let i=n-1;i>0;i--){const w=link[i]/g[i],p=par[i];g[p]+=w*(g[i]-link[i]);rhs[p]+=w*rhs[i];}
  const now=(j+1)*DT;
  for(let i=0;i<n;i++){
   const nv=(rhs[i]+(i?link[i]*v[par[i]]:0))/g[i];
   if(nv>=-5&&v[i]<-5&&now-last[i]>2&&(i===0||i===G.axon)){last[i]=now;if(i===0){localDA+=1;if(count)soma.push(t/1000);}else if(count)spikes.push(t/1000);}
   // Na⁺ entry at the voltage the implicit step solved for, so it matches the current the cable equation used.
   if(count){const q=(gn[i]*(55-nv)-gl[i]*nv)*DT;naCharge+=q;if(profile){naSec[i]+=q;if(!ax[i])caSec[i]+=ca[i];if(nv>=-5&&v[i]<-5&&now-lastAny[i]>2){lastAny[i]=now;hits[i]++;}}}
   v[i]=nv;
  }
  if(count&&recEvery&&j%recEvery===0)trace.push({t:t/1000,v:v[0],va:v[G.axon],vd:v[G.distal],ca:1000*ca[0]});
 }
 // Na⁺ entry (pA·ms = fC) -> ATP at one ATP per three Na⁺ extruded, in µM/s of whole-cell volume (µm³ = fL). The model has no explicit pump.
 const atp=naCharge/96485.3/3/G.volume*1e6/(duration/1000);
 const out={spikes,soma,trace,rate:spikes.length/(duration/1000),atp,d2};
 if(profile){const sec=duration/1000,counted=Math.round(duration/DT);out.profile={atp:naSec.map((q,i)=>q/96485.3/3/S[i].volume*1e6/sec),ca:caSec.map(x=>x/counted),rate:hits.map(x=>x/sec)};}
 return out;
}
