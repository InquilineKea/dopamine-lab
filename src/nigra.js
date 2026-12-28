// Multi-compartment SNc dopamine neuron, ported from nigra.js and channels.js of InquilineKea/sampledopamineneuron (commit 3b3e37e).
// Morphology: the reconstructed mouse SNc neuron of Meza et al. (2018), ModelDB 235320, with its axon arising from a dendrite; 150 compartments,
// 1 µF/cm², 150 Ω·cm. Channels: that repository's effective channel families (Boltzmann steady states with voltage-dependent relaxation), which are
// NOT the fitted kinetics of Meza et al.: fast Na⁺, delayed-rectifier and A-type K⁺, L-type Ca²⁺, SK, HCN, a Na⁺ leak that sets the pacemaker, and a
// D2-autoreceptor GIRK conductance driven by the cell's own somatic spikes. Axonal compartments carry only Na⁺ and delayed-rectifier K⁺.
// Units: mV, ms, pF, nS per pF, pA. Implicit (backward Euler) cable step of 0.1 ms with a tree solve; gates use exact relaxation fractions.
import {nigraTrace} from './nigraTrace.js';
const DT=.1,sig=z=>1/(1+Math.exp(-z)),rate=tau=>1-Math.exp(-DT/tau);
// Channel densities (nS/pF) and the kinetic settings that can be refitted. NIGRA_DEFAULT is the original uncalibrated set.
export const NIGRA_DEFAULT={na:28,k:18,a:1.1,sk:.14,cal:.045,h:.025,leakNa:.021,leak:.034,eLeak:-67,girk:.027,naAx:90,kAx:38,kTau:1,hTau:1,hcnHalf:-82,hcnTau:150,aHalf:-43,bTau:1,caTau:95,skK:.015625,kin:0,aSlope:8,bHalf:-72,bSlope:6,bTau0:20,skN:3};
// Channel set fitted (CMA-ES) to the P21–P23 group means of Dufour et al. 2014 (eLife 3:e04059, Table 1; rat SNc slices), using the A-type K⁺ and SK forms
// of Meza et al. 2018 (ModelDB 235320: slowhh3.mod, newkca.mod) in place of the default ones (kin:1, skN:4). Membrane time constant and rebound delay stay short.
export const NIGRA_DUFOUR={kin:1,skN:4,na:25.02,k:6.223,a:0.06443,sk:0.03001,cal:0.1327,h:0.06772,leakNa:0.001068,leak:0.001945,naAx:23.65,kAx:17.76,kTau:1.17,hTau:0.6676,hcnTau:3008.0,caTau:69.39,skK:0.01014,aSlope:59.3,bSlope:0.7054,bTau0:113.7,eLeak:-76.89,hcnHalf:-89.14,aHalf:-28.52,bHalf:-63.51};
const NT=2601,tables=new Map();
function table(P){
 const key=[P.kTau,P.hTau,P.hcnHalf,P.hcnTau,P.aHalf,P.bTau,P.kin,P.aSlope,P.bHalf,P.bSlope,P.bTau0].join();let T=tables.get(key);if(T)return T;
 T={};for(const k of ['m','ais','h','hRate','k','kRate','a','aRate','b','bRate','l','hcn'])T[k]=new Float64Array(NT);
 for(let i=0;i<NT;i++){const v=i/10-140;T.m[i]=sig((v+32)/5.5);T.ais[i]=sig((v+38)/5.5);T.h[i]=sig(-(v+52)/5.8);T.hRate[i]=rate(P.hTau*(.65+4.5*sig(-(v+42)/6)));
  T.k[i]=sig((v+23)/7.5);T.kRate[i]=rate(P.kTau*(1.25+3*sig(-(v+32)/8)));if(P.kin){T.a[i]=sig((v-P.aHalf)/P.aSlope);T.aRate[i]=rate(2*Math.exp(-(v+50)*(v+50)/550)+1.1);T.b[i]=sig(-(v-P.bHalf)/P.bSlope);T.bRate[i]=rate(P.bTau0);}
  else{T.a[i]=sig((v-P.aHalf)/8);T.aRate[i]=.1175;T.b[i]=sig(-(v+72)/6);T.bRate[i]=rate(P.bTau*(18+42*sig(-(v+50)/8)));}T.l[i]=sig((v+38)/6);T.hcn[i]=sig(-(v-P.hcnHalf)/7);}
 T.hcnRate=P.hcnTau===150?.00067:rate(P.hcnTau);
 if(tables.size>64)tables.clear();tables.set(key,T);return T;
}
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
export function simulateNigra({duration=1000,protocol=()=>0,record=0,warmup=3000,d2:d2gain=1,profile=false,params,dend=1}={}){
 const P=params?{...NIGRA_DEFAULT,...params}:NIGRA_DEFAULT,T=table(P);
 const G=nigraGeometry(),n=G.n,S=G.sections,F=()=>new Float64Array(n);
 const v=F().fill(-63),m=F(),h=F(),k=F(),a=F(),b=F(),l=F(),hc=F(),ca=F().fill(.12),g=F(),rhs=F(),last=F().fill(-1e4),gn=F(),gl=F(),gc=F(),cap=F(),link=F(),par=new Int32Array(n),ax=new Uint8Array(n);
 const i0=idx(-63);for(let i=0;i<n;i++){m[i]=T.m[i0];h[i]=T.h[i0];k[i]=T.k[i0];a[i]=T.a[i0];b[i]=T.b[i0];l[i]=T.l[i0];hc[i]=T.hcn[i0];cap[i]=S[i].cap;link[i]=S[i].link;par[i]=S[i].parent;ax[i]=S[i].branch>=58?1:0;}
 // dend: length of every dendritic section as a fraction of the reconstruction, at unchanged diameter, so its membrane area and axial resistance scale with it.
 if(dend!==1){const de=i=>S[i].branch>0&&S[i].branch<58,res=i=>S[i].resistance*(de(i)?dend:1);for(let i=0;i<n;i++){if(de(i))cap[i]*=dend;if(par[i]>=0)link[i]=2/(res(i)+res(par[i]));}}
 const vol=i=>S[i].volume*(dend!==1&&S[i].branch>0&&S[i].branch<58?dend:1);let volume=0;for(let i=0;i<n;i++)volume+=vol(i);
 const spikes=[],soma=[],trace=[],steps=Math.round((duration+warmup)/DT),recEvery=record?Math.max(1,Math.round(record/DT)):0;
 let localDA=0,d2=0,naCharge=0,caCharge=0;const naSec=profile?F():null,caSec=profile?F():null,hits=profile?F():null,lastAny=profile?F().fill(-1e4):null;
 for(let j=0;j<steps;j++){
  const t=j*DT-warmup;
  if(j%10===0){localDA*=.995;d2+=(d2gain*localDA/(2+localDA)-d2)/140;}
  const girk=P.girk*d2,leakNa=P.leakNa*(1-.25*d2),count=t>=0;
  for(let i=0;i<n;i++){
   const x=idx(v[i]),vi=v[i],c=cap[i];
   m[i]+=((ax[i]?T.ais[x]:T.m[x])-m[i])*.7135;h[i]+=(T.h[x]-h[i])*T.hRate[x];k[i]+=(T.k[x]-k[i])*T.kRate[x];
   const k2=k[i]*k[i];
   if(ax[i]){
    const na=P.naAx*m[i]*m[i]*m[i]*h[i],gK=P.kAx*k2*k2;
    gn[i]=c*na;
    g[i]=c*(1/DT+P.leak+na+gK)+link[i];rhs[i]=c*(vi/DT+P.leak*P.eLeak+55*na-90*gK);
   }else{
    a[i]+=(T.a[x]-a[i])*T.aRate[x];b[i]+=(T.b[x]-b[i])*T.bRate[x];l[i]+=(T.l[x]-l[i])*.0645;hc[i]+=(T.hcn[x]-hc[i])*T.hcnRate;
    const na=P.na*m[i]*m[i]*m[i]*h[i],c3=P.skN===3?ca[i]*ca[i]*ca[i]:Math.pow(ca[i],P.skN),gK=P.k*k2*k2+P.a*a[i]*a[i]*a[i]*b[i]+P.sk*c3/(P.skK+c3)+girk,gca=P.cal*l[i]*l[i],ih=P.h*hc[i];
    gn[i]=c*na;gl[i]=c*leakNa;gc[i]=c*gca;
    ca[i]+=DT*(gca*(115-vi)*.019-ca[i]/P.caTau);
    g[i]=c*(1/DT+P.leak+na+gK+gca+ih+leakNa)+link[i];rhs[i]=c*(vi/DT+P.leak*P.eLeak+55*na-90*gK+115*gca-35*ih);
   }
  }
  rhs[0]+=(t>=0?protocol(t):0)*1e3*G.cap;
  for(let i=n-1;i>0;i--){const w=link[i]/g[i],p=par[i];g[p]+=w*(g[i]-link[i]);rhs[p]+=w*rhs[i];}
  const now=(j+1)*DT;
  for(let i=0;i<n;i++){
   const nv=(rhs[i]+(i?link[i]*v[par[i]]:0))/g[i];
   if(nv>=-5&&v[i]<-5&&now-last[i]>2&&(i===0||i===G.axon)){last[i]=now;if(i===0){localDA+=1;if(count)soma.push(t/1000);}else if(count)spikes.push(t/1000);}
   // Na⁺ and Ca²⁺ entry at the voltage the implicit step solved for, so they match the currents the cable equation used.
   if(count){const q=(gn[i]*(55-nv)-gl[i]*nv)*DT;naCharge+=q;caCharge+=gc[i]*(115-nv)*DT;if(profile){naSec[i]+=q;if(!ax[i])caSec[i]+=ca[i];if(nv>=-5&&v[i]<-5&&now-lastAny[i]>2){lastAny[i]=now;hits[i]++;}}}
   v[i]=nv;
  }
  if(count&&recEvery&&j%recEvery===0)trace.push({t:t/1000,v:v[0],va:v[G.axon],vd:v[G.distal],ca:1000*ca[0]});
 }
 // Na⁺ entry (pA·ms = fC) -> ATP at one ATP per three Na⁺ extruded, in µM/s of whole-cell volume (µm³ = fL). The model has no explicit pump.
 const atp=naCharge/96485.3/3/volume*1e6/(duration/1000);
 // Ca²⁺ entry through the L-type channel (same units) -> ATP at one ATP per Ca²⁺ (two charges), µM/s of whole-cell volume.
 const atpCa=caCharge/96485.3/2/volume*1e6/(duration/1000);
 const out={spikes,soma,trace,rate:spikes.length/(duration/1000),atp,atpCa,d2};
 if(profile){const sec=duration/1000,counted=Math.round(duration/DT);out.profile={atp:naSec.map((q,i)=>q/96485.3/3/vol(i)*1e6/sec),ca:caSec.map(x=>x/counted),rate:hits.map(x=>x/sec)};}
 return out;
}
