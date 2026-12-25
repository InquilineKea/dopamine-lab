// Membrane models that produce the action potentials driving release.
// DA neuron: somatic mechanisms of Kuznetsova et al. (2010), ModelDB 127507 (hh3, cachan, kca, leak, pump,
// Na and Ca balance), collapsed to one isopotential compartment. Units: mV, ms, mA/cm2, S/cm2, mM.
// MSN: McCarthy et al. (2011) single compartment (Na, K, leak, M-current). Units: mV, ms, uA/cm2, mS/cm2.
const boltz=(x,y,z)=>1/(1+Math.exp(-(x-y)/z));
const FARADAY=96485.3,RT_F=8.31446*(35+273.15)/FARADAY*1000;
export const daModel={gna:550e-6,gkdr:665e-6,ga:285e-6,qv:60,qs:5,gcal:11.196e-6,gsk:59e-6,kmsk:.00019,ek:-90,eca:120,nao:145,
 glk:5.5e-6,glna:2.375e-6,glca:.0136e-6,pumpmax:.0092,kmpump:10,fca:.05,capumpmax:.00191,kmca:.0005,fna:2,diam:15,cm:1,vinit:-62.6,nainit:.8,cainit:2e-5};
// protocol(tMs) returns injected current density in mA/cm2 (positive depolarizes).
export function simulateDA({duration=1000,dt=.02,protocol=()=>0,record=0,warmup=3000}={}){
 const P=daModel;let v=P.vinit,nai=P.nainit,cai=P.cainit;
 let m=boltz(v,-34.6,6),h=boltz(v,-56.8,-7.8),n=boltz(v,-25,12),p=boltz(v,-43,24),q=boltz(v,-P.qv,-P.qs),dl=boltz(v,-45,5);
 const spikes=[],trace=[],steps=Math.round((duration+warmup)/dt),recEvery=record?Math.max(1,Math.round(record/dt)):0;
 let above=false,pumpSum=0,caSum=0;
 for(let j=0;j<steps;j++){
  const t=j*dt-warmup;
  const mtau=boltz(v,-45,-1.5)-boltz(v,-65,-.5)+.04,htau=168*boltz(v,-29,-4.5)-168*boltz(v,-49,-2)+2,ntau=19/(1+Math.exp((v+39)/8))+1,ptau=2*Math.exp(-(v+50)*(v+50)/550)+1.1;
  const cv=v+70,dltau=18*Math.exp(-cv*cv/625)+.3;
  m+=(boltz(v,-34.6,6)-m)*(1-Math.exp(-dt/mtau));h+=(boltz(v,-56.8,-7.8)-h)*(1-Math.exp(-dt/htau));n+=(boltz(v,-25,12)-n)*(1-Math.exp(-dt/ntau));
  p+=(boltz(v,-43,24)-p)*(1-Math.exp(-dt/ptau));q+=(boltz(v,-P.qv,-P.qs)-q)*(1-Math.exp(-dt/20));dl+=(boltz(v,-45,5)-dl)*(1-Math.exp(-dt/dltau));
  const ena=RT_F*Math.log(P.nao/nai),r=P.kmsk/cai,r2=r*r;
  const iNa=P.gna*m*m*m*h*(v-ena),iK=(P.gkdr*n*n*n+P.ga*p*p*p*q+P.gsk/(1+r2*r2)+P.glk)*(v-P.ek);
  const iCa=(P.gcal*dl+P.glca)*(v-P.eca),iNaL=P.glna*(v-ena),pump=P.pumpmax/(1+Math.pow(P.kmpump/nai,1.5));
  const inj=t>=0?protocol(t):0;
  v+=dt*1000/P.cm*(inj-(iNa+iNaL+iK+iCa+pump));
  nai+=dt*(-P.fna*(iNa+iNaL+3*pump)*4e4/(P.diam*FARADAY));
  cai+=dt*(-P.fca*(iCa+P.capumpmax/(1+P.kmca/cai))*4e4/(2*P.diam*FARADAY));if(cai<1e-9)cai=1e-9;
  if(t>=0){pumpSum+=pump*dt;caSum+=-iCa*dt;if(!above&&v>-20){above=true;spikes.push(t/1000);}else if(above&&v<-40)above=false;if(recEvery&&j%recEvery===0)trace.push({t:t/1000,v,ca:cai*1e6});}
  else if(!above&&v>-20)above=true;else if(above&&v<-40)above=false;
 }
 // Mean pump current (mA/cm2) -> ATP use in uM/s of somatic volume: one ATP per pump cycle (one net charge), area/volume = 4/diam.
 const atp=pumpSum/duration*4e4/(P.diam*FARADAY)*1e6;
 return {spikes,trace,rate:spikes.length/(duration/1000),atp,ca:caSum/duration};
}
export const msnModel={gna:100,ena:50,gk:80,ek:-100,gl:.1,el:-67,gm:1.3,q10:3.209,cm:1};
const safe=(x,y)=>Math.abs(x/y)<1e-6?y:x/(1-Math.exp(-x/y));
export function simulateMSN({duration=1000,dt=.01,drive=1.2,record=.1,gm=msnModel.gm,warmup=500}={}){
 const P=msnModel;let v=-63,m=0,h=1,n=0,pm=0;const spikes=[],trace=[],steps=Math.round((duration+warmup)/dt),recEvery=Math.max(1,Math.round(record/dt));let above=false;
 for(let j=0;j<steps;j++){
  const t=j*dt-warmup;
  const am=.32*safe(v+54,4),bm=.28*safe(-(v+27),5),ah=.128*Math.exp(-(v+50)/18),bh=4/(1+Math.exp(-(v+27)/5)),an=.032*safe(v+52,5),bn=.5*Math.exp(-(v+57)/40);
  const ap=P.q10*1e-4*safe(v+30,9),bp=P.q10*1e-4*safe(-(v+30),9);
  const gate=(x,a,b)=>{const inf=a/(a+b);return inf+(x-inf)*Math.exp(-dt*(a+b));};
  m=gate(m,am,bm);h=gate(h,ah,bh);n=gate(n,an,bn);pm=gate(pm,ap,bp);
  const n2=n*n;v+=dt/P.cm*(drive-P.gna*m*m*m*h*(v-P.ena)-(P.gk*n2*n2+gm*pm)*(v-P.ek)-P.gl*(v-P.el));
  if(!above&&v>-20){above=true;if(t>=0)spikes.push(t/1000);}else if(above&&v<-40)above=false;
  if(t>=0&&j%recEvery===0)trace.push({t:t/1000,v});
 }
 return {spikes,trace,rate:spikes.length/(duration/1000)};
}
