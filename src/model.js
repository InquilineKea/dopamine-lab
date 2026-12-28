import morph from './morphologies.js';
import {R,redoxDefaults,redoxFields,freeIron,phaseFactors,enzymeExtent,initRedox,slowStep,slowGeometry,A,spikeATP,fullArbor} from './redox.js';
export {A,spikeATP};
import {simulateDA} from './electro.js';
import {simulateNigra,nigraGeometry,NIGRA_DUFOUR} from './nigra.js';
import {calibration} from './calibrationFit.js';
// Membrane model that produces the spikes: 'one' = one-compartment Kuznetsova reduction, 'multi' = 150-compartment reconstructed SNc neuron (nigra.js). 'dufour' = the same neuron with the channel set fitted to Dufour et al. 2014.
export const isMulti=k=>k==='multi'||k==='dufour';
const membrane=(k,dend=1)=>isMulti(k)?o=>simulateNigra({...o,dend,profile:true,params:k==='dufour'?NIGRA_DUFOUR:undefined}):simulateDA;
export const defaults = {...redoxDefaults,load:1, release:1, rundown:0, drive:0, firing:'tonic', membrane:'one', neuron:'MYUX119', vesicle:'one', ledger:0, calibrated:0, oxBound:0, dopalAdduct:1, dopalHold:0, quinoneAdduct:1, peroxideDamage:1, jcys:1, nqoQ:0, vatpase:1, refill:1, caMito:1, vmat:1, leak:1, dat:1, mao:1, aldh:1, nqo:1, gst:1, gsh:1, regen:1, prx:1, gpx:1, cat:1, asc:1, repair:1, energy:1, iron:1, diffusion:1, oxidation:1, adduction:1, ph:7.4, feedback:0, axonLoss:0, dendrite:1, dendFollow:0, plast:0, degen:0, drugPeak:0, drugEvery:0, trkb:1, mtor:1, arbor:0, axonCost:0, cargo:0, motor:1, cargoMake:1, cargoHit:1, source:'all', duration:300, recovery:300};
export const fields = {
 ...redoxFields,
 c:{label:'Cytosolic dopamine',unit:'µM',diff:206}, v:{label:'Vesicular dopamine',unit:'µM equivalent',diff:0},
 e:{label:'Extracellular dopamine',unit:'µM',diff:0}, q:{label:'Dopamine-o-quinone',unit:'µM',diff:206},
 a:{label:'Aminochrome',unit:'µM',diff:206}, l:{label:'DOPAL',unit:'µM',diff:206},
 h:{label:'Hydrogen peroxide',unit:'µM',diff:386}, g:{label:'Reduced glutathione',unit:'µM',diff:163},
 vr:{label:'Releasable vesicular dopamine (two-pool mode)',unit:'µM equivalent',diff:0}, grad:{label:'Vesicular proton gradient (two-pool mode)',unit:'fraction of maximum',diff:0},
 pump:{label:'ATP to extrude Na⁺ entry (unified cell)',unit:'µM/s',diff:0}, ca:{label:'Ca²⁺ signal relative to pacemaking soma (unified cell)',unit:'ratio',diff:0},
 gssg:{label:'Glutathione disulfide (stoichiometric ledger)',unit:'µM',diff:0}, gsx:{label:'Glutathione lost as exported dopamine conjugates (ledger, cumulative)',unit:'µM',diff:0},
 atp:{label:'ATP availability',unit:'fraction',diff:0}, nad:{label:'NADPH availability',unit:'fraction',diff:0},
 bq:{label:'Quinone protein adducts',unit:'µM damage equivalents',diff:0}, bl:{label:'DOPAL protein adducts',unit:'µM damage equivalents',diff:0},
 bh:{label:'Oxidative protein damage',unit:'µM damage equivalents',diff:0}, b:{label:'Total protein damage proxy',unit:'µM damage equivalents',diff:0}
};
export const buffers=[['vmat','Vesicular sequestration'],['nqo','NQO1'],['gst','GST conjugation'],['gsh','GSH reserve'],['regen','GSH / NADPH regeneration'],['aldh','ALDH'],['prx','Peroxiredoxin / thioredoxin'],['gpx','Glutathione peroxidase'],['cat','Catalase'],['asc','Ascorbate'],['repair','Protein turnover']];
export const MEZA='Meza2018';
export const neurons=[...morph.da.map(n=>n.name),MEZA];
// Unified cell: with the Meza reconstruction and the 150-compartment membrane model, chemistry nodes read their own electrical compartment (geom.sec).
// ATP: supply gains headroom × (pacemaking Na⁺-extrusion demand / pool), and demand drains the local pool. Headroom and pool are assumptions.
// Two-pool vesicles: reserve and releasable pools with a V-ATPase proton gradient, after the VMAT2 lab of InquilineKea/sampledopamineneuron
// (gradient 0.8 and both pools 75% full at rest, releasable pool one sixth of the store; kinetics illustrative there and here).
export const U={atpPool:2500,headroom:4,grad0:.8,pumpRate:.6,gradLeak:.05,gradUse:.08,fill0:.75,ready:1/6};
// Stoichiometric ledger (optional, p.ledger). ATP prices, in ATP per molecule: VMAT2 exchanges 2 H⁺ per dopamine and the V-ATPase pumps about 2.5 H⁺ per ATP
// (0.8 per dopamine loaded); DAT cotransports 2 Na⁺ per dopamine and the Na⁺/K⁺-ATPase extrudes 3 Na⁺ per ATP (0.67); the plasma-membrane Ca²⁺ pump uses 1 per Ca²⁺;
// glutathione synthesis uses 2 per GSH. ASSUMED magnitudes: vesicular proton leak costs hLeak × the resting loading cost per unit VMAT2 capacity; total Ca²⁺ entry
// per spike caSpike (µM), which in the unified cell is scaled by each compartment's mean Ca²⁺ (proportional to its L-type influx, so it continues when the cell is silenced); maintenance cost maint (µM ATP/s) per 1× of extra expressed capacity; GSSG reduction constant kGR (s⁻¹); the cysteine-limited ceiling of
// de novo GSH synthesis jCys (µM/s) and its feedback constant kSyn (s⁻¹).
export const L={atpPerDA:.8,atpPerDAT:2/3,atpPerCa:1,atpPerGSH:2,hLeak:.5,caSpike:1,maint:.5,kGR:.5,jCys:.1,kSyn:.001};
// Calibrated preset (off by default). Fitted by scripts/calibrate.mjs; targets, residuals and limits are in src/calibration.json and the Calibration tab.
// vmat, mao, aldh multiply the reference rate constants; ox scales the illustrative 1e-3 /s autoxidation constant; seed only starts the pre-equilibration near steady state.
export const C={...calibration.fit};
const C1={vmat:1,mao:1,aldh:1,ox:1};
// Neuromelanin-implied dopamine oxidation (p.oxBound, only with p.calibrated): the multiple of the calibrated oxidation flux that would build neuromelanin
// at the upper measured rate if every oxidized dopamine molecule became pigment. It is the least oxidation that accounts for the pigment, not a ceiling; the buffer-chemistry constant in C.ox is lower still.
export const OX_BOUND=calibration.nmFlux[1]/calibration.after.oxFlux;
const CB={...C,ox:C.ox*OX_BOUND};
export const cal=(p)=>p.calibrated?(p.oxBound?CB:C):C1;
export const coupled=(geom,p)=>!!geom.sec&&isMulti(p.membrane);
// Published transport constants (see sources.js). Concentrations in terminals follow Best et al.: per tissue share 1/rho of one release site.
export const K={Dfree:763,cyto:.27,alphaStr:.21,lambdaStr:1.54,alphaSnc:.30,lambdaSnc:1.58,vmaxStr:4.1,kmStr:.21,kSnc:.12,kNs:.007,pr:.06,rho:.104,q:3000,qSnc:14000,vref:60.7,d1:1,d2:.01};
// Molecules per vesicle. q: released by one fusion at a midbrain dopamine axon varicosity in culture (Pothos et al. 1998). qSnc: one somatodendritic event in SNc slices
// (Jaffe et al. 1998). The 9,800 used for striatum by Rice & Cragg (2008), and here until now, is not a measurement: it is 14,000 × 0.21/0.30, chosen so that Q/α is equal in the two regions.
// Neither number moves the pool concentration. Dreyer et al. (2010) did not measure the 6%: they computed it as R·content/(ρ·q) from R, the fraction of the store released per
// action potential, so ρ and q cancel in K.fRel and one spike adds R × store / α. R (0.05%) is the average over long 4 to 20 Hz trains in slices (Gubernator et al. 2009).
K.fRel=K.pr*K.q/(K.vref*602.2/K.rho); // train-average fraction of the reference store released per spike; still used for somatodendritic release and, unless p.rundown is on, for terminals
// Release after rest and its run-down (p.rundown, off by default). All measurements are from mouse striatum; none is a dopamine concentration.
// fPool: share of a releasing varicosity's vesicles that fuse on the first pulse, 4.7/28.5; fActive: share of varicosities that release at all (both Pereira et al. 2016, FFN200).
// ppr: second release ÷ first at 100 ms, light-evoked (Liu et al. 2018). w, tau: the two components of recovery between pulses (Schmitz et al. 2002, wild type).
// u, the availability lost per release, follows from ppr. Run-down is a property of the axon here and does not depend on how much was released (Condon et al. 2019).
// Run-down is PHENOMENOLOGICAL: a curve standing in for vesicle depletion, release-independent axonal depression, D2 autoreceptors on terminals and, in slices, nicotinic
// receptors driven by cholinergic interneurons. None of these is in the model, so how release depends on firing rate is described here and not predicted.
// vesicles: mean count in a dopamine terminal isolated from mouse striatum, near-empty ones included (Lapios et al. 2025).
export const STP={fPool:4.7/28.5,fActive:.172,vesicles:28,ppr:.41,w:[.38,.62],tau:[3,20]};
STP.u=(1-STP.ppr)/STP.w.reduce((a,w,j)=>a+w*Math.exp(-.1/STP.tau[j]),0);
// Vesicles per releasing varicosity per pulse. The optical fraction times the counted vesicles is 4.6, but release models such as Dreyer et al. (2010) let a site release at most one.
// Both cannot hold, so the ceiling of one is applied. It is an assumption for dopamine, not a measurement, and it is the most one vesicle could do: every releasing site
// fires and the vesicle empties. No constant here was chosen for the peak it gives.
K.fOptical=STP.fPool*STP.fActive; // fraction of the store released by one pulse after rest, as measured with FFN200
K.fRest=Math.min(STP.fPool,1/STP.vesicles)*STP.fActive; // the same, held to one vesicle per releasing varicosity
// How far the ceiling moves with its inputs (µM after one pulse): vesicle counts from three preparations, active shares from two, and a vesicle that lets out only K.q molecules.
export const siteVesicles=({vesicles=STP.vesicles,fActive=STP.fActive,q=Infinity}={})=>{const perSite=K.vref*602.2/K.rho,content=perSite/vesicles;
 return {perSite,content,optical:STP.fPool*vesicles,ceiling:Math.min(q,content)*fActive*K.rho/602.2/K.alphaStr};};
// The optical first-pulse fraction (K.fOptical) recovered from two other data sets, by dividing their release per pulse during a train by the settled availability at that rate. Percent of store per pulse:
// Gubernator et al. (2009), half-times of 330 and 257 s at 1 and 4 Hz; Pereira et al. (2016), 5, 41 and 135 pulses to half at 0.1, 1 and 4 Hz in the 17.2% of varicosities that release.
// Rates of 15 Hz and above are left out: the run-down model releases too little there.
export const restedEstimates=()=>{const at=hz=>settled({spikes:Float64Array.from({length:Math.ceil(200*hz)},(_,i)=>i/hz),period:Math.ceil(200*hz)/hz}).mean;
 return [{id:'direct',hz:null,frac:K.fOptical},...[[1,330],[4,257]].map(([hz,half])=>({id:'gubernator',hz,frac:Math.LN2/(half*hz)/at(hz)})),...[[.1,5],[1,41],[4,135]].map(([hz,n])=>({id:'pereira',hz,frac:STP.fActive*(1-Math.pow(2,-1/n))/at(hz)}))];};
// Fate of dopamine-o-quinone, from scripts/network.py of InquilineKea/da-detox-qc at 7a75213ec2f29c4a6390126fad25746f40dff38b. Second-order constants in µM⁻¹ s⁻¹ at pH 7.4:
// cysteine from Jameson et al. 2004 (50 µM cysteine reacts 2000× faster than cyclization), GSH and lysine from the relative rates of Tse et al. 1976
// (Cys 2100 : GSH 1400 : Lys 0.47), cyclization 0.15 s⁻¹ (Tse 1976). Assumed there, not measured: ascorbate set to GSH/1.2, protein cysteine given
// cysteine's thiolate rate, the amine pKa of 9.6, and the pools (µM) of free cysteine, ascorbate and reactive protein cysteine and lysine.
// Only the deprotonated thiol, amine or ascorbate reacts, so every rate follows its Henderson–Hasselbalch fraction at the cytosolic pH.
export const Q={cyc:.15,cys:6,gsh:6*1400/2100,lys:6*.47/2100,asc:6*1400/2100/1.2,pKa:{amine:9.6,cys:8.3,gsh:8.8,protCys:8.5,lys:10.5,asc:4.1},pool:{cys:50,asc:1000,protCys:100,protLys:5000},gst:.025,rev:'7a75213ec2f29c4a6390126fad25746f40dff38b'};
const dep=(pH,pKa)=>1/(1+Math.pow(10,pKa-pH));
export function quinoneRates(pH=7.4){
 const s=k=>dep(pH,Q.pKa[k])/dep(7.4,Q.pKa[k]);
 return {cyc:Q.cyc*s('amine'),gsh:Q.gsh*s('gsh'),cys:Q.cys*s('cys'),protCys:Q.cys/dep(7.4,Q.pKa.cys)*dep(pH,Q.pKa.protCys),protLys:Q.lys*s('lys'),asc:Q.asc*s('asc')};
}
// First-order loss rates of the quinone (s⁻¹) for GSH concentration g (µM) and the control multipliers.
export function quinoneSinks(p,g,k=quinoneRates(p.ph)){
 return {qg:(k.gsh+Q.gst*p.gst)*g,qy:k.cys*Q.pool.cys,qa:k.asc*Q.pool.asc*p.asc,qp:(k.protCys*Q.pool.protCys+k.protLys*Q.pool.protLys)*p.adduction,qc:k.cyc};
}
const density={soma:.3,dendrite:.15,axon:.35,terminal:.35,bouton:1};
// Chemistry nodes on the Meza et al. (2018) reconstruction used by the 150-compartment membrane model. Each node records its electrical compartment.
function mezaNodes(dx){
 const S=nigraGeometry().sections,nodes=[],last=[];let dend=0,axon=0;
 S.forEach((sec,k)=>{
  const P0=sec.points,region=sec.branch===0?'soma':sec.branch>=58?'axon':'dendrite';
  if(k===0){const R=Math.cbrt(3*sec.volume/(4*Math.PI)),m=P0[P0.length>>1];nodes.push({parent:-1,px:m[0],py:m[1],pz:m[2],volume:sec.volume,area:1,len:1,region,zone:0,density:density.soma,distance:0,radius:R,sec:0});last[0]=0;return;}
  // Traced points can be more than 10 µm apart: interpolate so that no chemistry volume is longer than 2·dx.
  const P=[P0[0]];for(let j=1;j<P0.length;j++){const a=P0[j-1],b=P0[j],c=Math.max(1,Math.ceil(Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2])/dx));for(let i=1;i<=c;i++)P.push(a.map((x,k)=>x+(b[k]-x)*i/c));}
  let q=last[sec.parent],len=0,vol=0;
  for(let j=1;j<P.length;j++){
   const a=P[j-1],b=P[j],d=Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]),ra=Math.max(.15,a[3]/2),rb=Math.max(.15,b[3]/2);len+=d;vol+=Math.PI*d*(ra*ra+ra*rb+rb*rb)/3;
   if(len<dx&&j!==P.length-1)continue;if(!len)continue;
   nodes.push({parent:q,px:b[0],py:b[1],pz:b[2],volume:vol,area:vol/len,len,region,zone:0,density:density[region],distance:nodes[q].distance+len,radius:Math.sqrt(vol/len/Math.PI),sec:k});
   q=nodes.length-1;if(region==='axon')axon+=len;else dend+=len;len=vol=0;
  }
  last[k]=q;
 });
 return {nodes,cell:{name:MEZA,region:'substantia nigra · pars compacta',species:'mouse',strain:'',method:'Meza et al. (2018) reconstruction, ModelDB 235320',dendLen:Math.round(dend),axonLen:Math.round(axon),somaR:+nodes[0].radius.toFixed(1)}};
}
export function geometry(dx=2,name='MYUX119',full=0) {
 const meza=name===MEZA?mezaNodes(dx):null,cell=meza?meza.cell:morph.da.find(n=>n.name===name)||morph.da[2],s=meza?[]:cell.swc,N=s.length/6,R=Math.max(5,cell.somaR);
 const nodes=meza?meza.nodes:[{parent:-1,px:0,py:0,pz:0,volume:4/3*Math.PI*R**3,area:1,len:1,region:'soma',zone:0,density:density.soma,distance:0,radius:R}],map=new Int32Array(N);
 for(let i=0;i<N;i++){
  const t=s[6*i],p=s[6*i+5];if(t===1||p<0){map[i]=0;continue;}
  const x=s[6*i+1],y=s[6*i+2],z=s[6*i+3],r=Math.max(.15,s[6*i+4]/10),x0=s[6*p+1],y0=s[6*p+2],z0=s[6*p+3];
  const L=Math.max(.5,Math.hypot(x-x0,y-y0,z-z0)),count=Math.ceil(L/(2*dx)),dl=L/count,region=t===2?'axon':'dendrite';let q=map[p];
  for(let j=1;j<=count;j++){nodes.push({parent:q,px:x0+(x-x0)*j/count,py:y0+(y-y0)*j/count,pz:z0+(z-z0)*j/count,volume:Math.PI*r*r*dl,area:Math.PI*r*r,len:dl,region,zone:0,density:density[region],distance:nodes[q].distance+dl,radius:r});q=nodes.length-1;}
  map[i]=q;
 }
 // Fit the reconstruction (x-y projection) into the left of an 800 x 430 drawing.
 let x0=1e9,x1=-1e9,y0=1e9,y1=-1e9;for(const n of nodes){x0=Math.min(x0,n.px);x1=Math.max(x1,n.px);y0=Math.min(y0,n.py);y1=Math.max(y1,n.py);}
 const scale=Math.min(510/(x1-x0||1),390/(y1-y0||1));for(const n of nodes){n.x=20+(n.px-x0)*scale+(510-(x1-x0)*scale)/2;n.y=20+(n.py-y0)*scale+(390-(y1-y0)*scale)/2;}
 const real=nodes.length;
 // Striatal terminal-field sample. The reconstructions stop in the midbrain, so this arbor is schematic and diffusively isolated from the soma.
 function branch(parent,x,y,length,start){
  const a=start||nodes[parent],count=Math.ceil(length/dx),dl=length/count;let p=parent;
  for(let j=1;j<=count;j++){
   const bouton=(((j-.5)*dl)%6)>=4,r=bouton?.4:.15,region=bouton?'bouton':'terminal';
   nodes.push({parent:p,x:a.x+(x-a.x)*j/count,y:a.y+(y-a.y)*j/count,volume:Math.PI*r*r*dl,area:Math.PI*.15*.15,len:dl,region,zone:1,density:density[region],distance:(p===parent&&start?0:nodes[p].distance)+dl,radius:r});p=nodes.length-1;
  }return p;
 }
 if(full)fullArbor(nodes,0,density,(d,b)=>({x:585+200*(d+.5+.3*b)/A.levels,y:215-(b?28:0)}));
 else{const trunk=branch(0,640,215,40,{x:585,y:215}),b1=branch(trunk,700,120,60),b2=branch(trunk,700,310,60);
 branch(b1,785,50,60);branch(b1,785,165,60);branch(b2,785,265,60);branch(b2,785,380,60);}
 const n=nodes.length,parent=new Int32Array(n),volume=new Float64Array(n),conduct=new Float64Array(n),zone=new Int8Array(n),up=new Float64Array(n),rel=new Float64Array(n),zoneVol=[0,0];
 nodes.forEach((a,i)=>{parent[i]=a.parent;volume[i]=a.volume;conduct[i]=i===real?0:a.area/a.len;zone[i]=a.zone;up[i]=a.zone===0?a.density:a.region==='bouton'?1:0;rel[i]=a.zone===0?.1*a.density:up[i];zoneVol[a.zone]+=up[i]*a.volume;});
 const sec=meza?Int32Array.from(nodes,a=>a.sec??-1):null;
 return {nodes,n,parent,volume,conduct,zone,up,rel,zoneVol,dx,real,scale,sec,full:full?1:0,cell:{name:cell.name,region:cell.region,species:cell.species,strain:cell.strain,method:cell.method,dendLen:cell.dendLen,axonLen:cell.axonLen,somaR:cell.somaR},totalVolume:volume.reduce((a,b)=>a+b,0)};
}
// Spike trains from the membrane model. Spikes before the repeated window are used once. With steady current the repeated window is a whole number of
// cycles of the settled firing pattern (the pacemaker fires doublets), so no interval is cut at the seam; bursts repeat 20 s of the 2 s forcing.
const trains=new Map(),PERIOD=20;
export function protocol(mode,drive){const base=drive*1e-3;return mode==='burst'?t=>base+((t%2000)<300?1e-3:0):mode==='silent'?()=>-.2e-3:()=>base;}
export function train(mode='tonic',drive=0,model='one',dend=1){
 if(!isMulti(model))dend=1;const key=mode+':'+drive+':'+model+(dend===1?'':':'+dend);
 if(!trains.has(key)){const r=membrane(model,dend)({duration:2*PERIOD*1000,warmup:10000,protocol:protocol(mode,drive)}),s=r.spikes,i0=s.findIndex(x=>x>=PERIOD);let start=PERIOD,period=PERIOD,n=i0<0?0:s.length-i0;
  if(mode!=='burst'&&n>2){const d=j=>s[j]-s[j-1],last=s.length-1;let m=0;for(let c=1;c<=8&&!m&&2*c<n;c++){let ok=true;for(let j=last;j>last-c;j--)if(Math.abs(d(j)-d(j-c))>.005)ok=false;if(ok)m=c;}
   if(m){n=Math.floor((n-1)/m)*m;start=s[i0];period=s[i0+n]-start;}}
  const steady=i0<0?[]:s.slice(i0,i0+n).map(x=>x-start);trains.set(key,{profile:r.profile,onset:Float64Array.from(s.filter(x=>x<start)),spikes:Float64Array.from(steady),start,period,rate:steady.length/period,atp:r.atp});}
 return trains.get(key);
}
const below=(a,x)=>{let lo=0,hi=a.length;while(lo<hi){const m=(lo+hi)>>1;if(a[m]<x)lo=m+1;else hi=m;}return lo;};
function cumulative(tr,t){if(t>=0&&t<tr.start)return below(tr.onset,t);const x=t<0?t:t-tr.start,k=Math.floor(x/tr.period),n=tr.spikes.length,rest=below(tr.spikes,x-k*tr.period);return (t<0?0:tr.onset.length)+k*n+rest;}
export const spikesBetween=(tr,t0,t1)=>cumulative(tr,t1)-cumulative(tr,t0);
const spikeTime=(tr,k)=>{const m=tr.onset.length,n=tr.spikes.length,j=k<0?k:k-m;if(k>=0&&k<m)return tr.onset[k];const c=Math.floor(j/n);return (k<0?0:tr.start)+c*tr.period+tr.spikes[j-c*n];};
const recover=(dep,dt)=>{for(let j=0;j<dep.length;j++)dep[j]*=Math.exp(-dt/STP.tau[j]);};
// One spike: returns the availability it finds (1 after rest) and lowers it.
export function useRelease(dep){let a=1;for(const d of dep)a-=d;for(let j=0;j<dep.length;j++)dep[j]+=STP.w[j]*STP.u*a;return a;}
// Spikes in [t0,t1), each weighted by the availability it finds. dep, the run-down state, is advanced to t1.
export function weightedSpikes(tr,t0,t1,dep){let sum=0,t=t0;for(let k=cumulative(tr,t0),b=cumulative(tr,t1);k<b;k++){const x=Math.min(t1,Math.max(t,spikeTime(tr,k)));recover(dep,x-t);t=x;sum+=useRelease(dep);}recover(dep,t1-t);return sum;}
// Settled run-down of a repeating train: state at the start of its window and mean availability per spike.
export function settled(tr){
 if(!tr.settled){const dep=new Float64Array(STP.w.length),n=tr.spikes.length;let mean=0;
  if(n)for(let c=0;c<20;c++){mean=0;let t=0;for(const x of tr.spikes){recover(dep,x-t);t=x;mean+=useRelease(dep)/n;}recover(dep,tr.period-t);}
  tr.settled={dep,mean};}
 return tr.settled;
}
// Backward Euler on a finite-volume tree; symmetric edge conductances conserve amount.
export function solveTree(geom,old,source,sink,diff,dt,out,work) {
 const {n,parent,volume,conduct}=geom, d=work.d,r=work.r,w=work.w;
 for(let i=0;i<n;i++){d[i]=volume[i]*(1+dt*sink[i]);r[i]=volume[i]*(old[i]+dt*source[i]);w[i]=dt*diff*conduct[i];}
 for(let i=1;i<n;i++){d[i]+=w[i];d[parent[i]]+=w[i];}
 for(let i=n-1;i>0;i--){const p=parent[i];d[p]-=w[i]*w[i]/d[i];r[p]+=w[i]*r[i]/d[i];}
 out[0]=r[0]/d[0];for(let i=1;i<n;i++)out[i]=(r[i]+w[i]*out[parent[i]])/d[i];
}
const blank=(n)=>new Float64Array(n);
export function newState(geom,p=defaults){const s={};for(const k of Object.keys(fields))s[k]=blank(geom.n);s.ez=new Float64Array([.02,.017]);s.dep=settled(train('tonic',0,p.membrane)).dep.slice();s.em=new Float64Array(2);s.v0=blank(geom.n);s.vm0=blank(geom.n);s.a0=blank(geom.n);for(let i=0;i<geom.n;i++){const a=geom.nodes[i];s.c[i]=2.65;s.v[i]=a.region==='bouton'?77:83*a.density;s.e[i]=s.ez[a.zone];}s.g.fill(2000);s.atp.fill(1);s.nad.fill(1);s.mito.fill(1);s.grad.fill(U.grad0);s.ca.fill(1);s.x=blank(geom.n).fill(1);s.r0=blank(geom.n);for(const c of T.kinds){s['s'+c]=blank(geom.n).fill(1);s['m'+c]=blank(geom.n).fill(1);}s.gap=new Float64Array(3*T.cells).fill(1);s.b0=blank(geom.n);if(p.calibrated&&C.seed)for(let i=0;i<geom.n;i++){const r=C.seed[geom.nodes[i].region];if(r){s.c[i]=r.c;s.l[i]=r.l;s.v[i]*=r.v;}}return s;}
// Optional structural state x of the striatal arbor (1 = intact). Both rates are assumptions, not fits.
// loss: damage formed above the resting rate, accumulated to b50 equivalents, removes 1 − 1/e of the intact structure; no measurement links the model's damage equivalents to axon loss, and real loss takes months to years.
// growth: +10% within 24 h is the size and timing Shao et al. 2021 measured for dendritic spines of cortical pyramidal neurons after psilocybin, transferred here to dopamine boutons.
export const X={b50:1,gain:.1,tau:12*3600};
// Dendritic length the 150-compartment membrane model is run with, as a fraction of the reconstruction: the set value, times the dendrites' own structure
// when they follow the loss and growth laws. Rounded to tenths because each value needs its own membrane run; limited to 0.3 to 1.2. The one-compartment membrane has no dendrites.
const dendMean=(geom,s)=>geom.nodes.some(a=>a.region==='dendrite')?mean(geom,s,'x','dendrite'):1;
export function dendScale(geom,s,p){if(!isMulti(p.membrane))return 1;const f=p.dendrite*(p.dendFollow&&s?dendMean(geom,s):1);return Math.round(10*Math.min(1.2,Math.max(.3,f)))/10;}
// Optional slow degeneration (weeks to months; off by default). All three time constants are assumed, set from rodent time courses and not fitted to this model's damage units:
// loss: with damage forming at twice the resting rate, intact arbor is lost with this time constant (days). Striatal dopamine axons are dystrophic about 4 weeks after AAV-A53T alpha-synuclein and striatal dopamine is reduced by 24 weeks (Chung et al. 2009).
// sprout: surviving arbor regrows towards 1 with this time constant (days). After a partial nigral lesion terminal density is lowest at 4 weeks and near normal by 16 weeks (Stanic et al. 2003).
// die: with the whole arbor lost, the chance that the cell body is still alive falls with this time constant (days); cell bodies are lost about 17 weeks after axon pathology starts at 4 (Chung et al. 2009).
export const D={loss:56,sprout:35,die:182};
// Optional pharmacology for the plasticity drug (off by default), written for psilocybin. Times in seconds.
// Published: plasma psilocin at half-maximal 5-HT2A occupancy 1.95 µg/L and maximal occupancy 76.6% (human PET, Madsen et al. 2019); psilocin elimination half-life about 3 h (Brown et al. 2017).
// Assumed: absorption time constant 1 h (puts the peak near 2 h); stim, the time for occupied receptors to switch on the TrkB-dependent signal (an hour of exposure is enough in culture, Ly et al. 2021);
// grow, how long that mTOR-dependent growth signal lasts once the drug is gone (growth continues over the following 72 h, Ly et al. 2021); keep, the time constant with which drug-grown structure is lost
// again (cortical spines are still raised 34 days after one dose, Shao et al. 2021). Size (+10%) and growth speed are X.gain and X.tau. None of this was measured in dopamine neurons.
export const P={ec50:1.95,occMax:.766,half:3*3600,absorb:3600,stim:3600,grow:72*3600,keep:60*86400};
const bate=u=>u>0?Math.exp(-Math.LN2*u/P.half)-Math.exp(-u/P.absorb):0,bateMax=bate(Math.log(P.half/Math.LN2/P.absorb)/(1/P.absorb-Math.LN2/P.half));
// Plasma psilocin (µg/L) at time t (s) after the first dose: peak is the peak of one dose; every (days) repeats the dose, 0 gives one dose.
export function drugLevel(t,peak,every=0){let c=0;const gap=every*86400;for(let k=gap>0?Math.floor(t/gap):0,n=0;k>=0&&n<40;k--,n++)c+=bate(t-k*gap);return peak*c/bateMax;}
export const occupancy=c=>P.occMax*c/(c+P.ec50);
// Optional axonal transport (p.cargo). Three cargo classes made only in the soma and carried outward: v = vesicle precursors (set VMAT2 loading capacity),
// m = mitochondria (set ATP supply), e = soluble enzymes (set dopamine synthesis). Speeds (µm/s): fast component 200–400 mm/day and mitochondria 50–100 mm/day
// (Lasek, Garner & Brady 1984); slow component b 2–8 mm/day (Scott et al. 2011), used for tyrosine hydroxylase although a ligated-nerve study found it moving far faster.
// Half-lives (days): synaptic proteins 2–5 in cultured cortical neurons (Cohen et al. 2013), also ASSUMED for the enzyme; striatal synaptic mitochondria 25.8 (mouse, median of 412 proteins).
// ASSUMED: gap, the axon length between the traced midbrain cell and the striatal arbor that the model does not draw; arbor, the path length of an arbor node that carries none;
// km, the ATP level (fraction of rest) at which motors run at half speed; stall, the rate at which cargo in transit is lost per µM damage equivalent in the compartment it crosses.
// Damage counts only above what the unstressed cell has accumulated by the same time (b0, integrated from the resting formation rate r0 with the unstressed cell's turnover: default repair, so damage retained because repair is lowered does count; this cell's ATP is used, so slower repair from low ATP alone does not).
// Each state is a ratio to the unstressed steady state, so an unstressed cell stays at 1 and no result changes.
export const T={kinds:['v','m','e'],speed:{v:3.5,m:.87,e:.058},half:{v:3.5,m:25.8,e:3.5},gap:4000,cells:200,arbor:400,km:.03,stall:1e-3};
function transport(geom,s,p,dt){
 const {n,nodes,parent,zone}=geom,h=T.gap/T.cells,f=a=>Math.max(0,a)/(Math.max(0,a)+T.km)*(1+T.km);
 T.kinds.forEach((c,ci)=>{
  const v0=T.speed[c],k=Math.log(2)/(T.half[c]*86400),u=s['m'+c],st=s['s'+c],g=s.gap;
  // Upwind, backward Euler, from the soma outward. a is the inflow coefficient that holds the ratio at 1 when nothing is impaired.
  // The soma loads cargo at its production rate (a flux), so uniformly slower motors pile cargo up along the way instead of delivering less.
  let up=p.cargoMake,rp=1;u[0]=p.cargoMake;
  for(let j=0;j<T.cells;j++){const q=ci*T.cells+j;g[q]=(g[q]+dt*(v0/h+k)*rp*up)/(1+dt*(v0*p.motor/h+k));up=g[q];rp=p.motor;}
  for(let i=1;i<n;i++){
   const a=nodes[i],z=zone[i],pa=parent[i],fromGap=z===1&&zone[pa]===0;
   if(z===0&&a.len===undefined){u[i]=u[0];continue;}
   const len=a.len??T.arbor,r=p.motor*f(s.atp[i]),inR=fromGap?p.motor:pa===0?1:p.motor*f(s.atp[pa]),inU=fromGap?up:u[pa];
   u[i]=(u[i]+dt*(v0/len+k)*inR*inU)/(1+dt*(v0*r/len+k+T.stall*p.cargoHit*(a.pair?(2*Math.max(0,s.b[i]-s.b0[i])+Math.max(0,s.b[a.pair]-s.b0[a.pair]))/3:Math.max(0,s.b[i]-s.b0[i]))));
  }
  // Delivery follows the cargo flux (speed × amount in transit), so stopped cargo supplies nothing; the stationed machinery relaxes to it with the cargo's half-life.
  const e=Math.exp(-k*dt);for(let i=0;i<n;i++){const x=i===0||(zone[i]===0&&nodes[i].len===undefined)?p.cargoMake:u[i]*p.motor*f(s.atp[i]);st[i]=x+(st[i]-x)*e;}
 });
}
export function workspace(n){const w={d:blank(n),r:blank(n),w:blank(n),src:blank(n),sink:blank(n),out:blank(n)};for(const k of ['pf','qn','gs','gr','g0','rel','vm','ma','ox','qg','qy','qa','qp','qc','an','ag','ap','ar','al','lp','hp','hg','hc','hd','synth','eff','dat','release','leak','enzyme','gain','fe','phaseG','phaseP'])w[k]=blank(n);return w;}
const cycleKeys=['synthesis','vmat','leak','release','dat','mao','oxidation','ecsLoss'];
const sumsKeys=['synthesis','vmat','mao','oxidation','qGSH','qCys','qAscorbate','qAdduct','cyclization','aNQO1','aGST','aAdduct','aSequester','aldh','lAdduct','peroxiredoxin','gpx','catalase','hDamage','turnover','enzymeOx','mitoPeroxide','qNQO1','gshSynth','gshExport','gshRecycled','atpVmat','atpDat','atpCa','atpGsh','atpMaint','atpNa'];
export function step(geom,s,p,dt,t,w,flux=null,averaged=false,exchange=null){
 w.kq=quinoneRates(p.ph);
 const {n,nodes,volume,zone,up,zoneVol}=geom, {src,sink,out}=w,drug=p.drugPeak>0,structure=p.axonLoss>0||p.plast>0||p.degen>0||drug;
 let grow=0;if(drug){s.rx??=new Float64Array(3);const c=drugLevel(t+dt/2,p.drugPeak,p.drugEvery),o=occupancy(c),a=o*p.trkb/P.stim,b=1/P.grow;s.rx[0]=c;s.rx[1]=o;s.rx[2]=a/(a+b)+(s.rx[2]-a/(a+b))*Math.exp(-(a+b)*dt);grow=p.mtor*s.rx[2]/X.tau;}
 let intact=1;if(structure){let a=0;for(let i=0;i<n;i++)if(zone[i]===1)a+=up[i]*volume[i]*s.x[i];intact=zoneVol[1]>0?a/zoneVol[1]:1;}
 const active=t>=0 && t<p.duration;
 const stress=(node)=>!active?0:p.source==='soma'?(node.region==='soma'?1:0):p.source==='boutons'?(node.region==='bouton'?1:0):1;
 function solve(k,diff){solveTree(geom,s[k],src,sink,diff*p.diffusion,dt,out,w);s[k].set(out);}
 function add(key,x,i){if(flux)flux[key]+=x*dt*volume[i]/geom.totalVolume;}
 function cyc(key,x,i){if(flux&&active&&nodes[i].region==='bouton')flux.cycle[key]+=x*dt*volume[i]/zoneVol[1]/p.duration;}
 // Action potentials: every somatic spike reaches all release sites; each site releases the expected amount.
 const dn=dendScale(geom,s,p),tr=active?train(p.firing,p.drive,p.membrane,dn):train('tonic',0,p.membrane,dn);
 const spikes=averaged?tr.rate*dt:spikesBetween(tr,t,t+dt),frac=[K.fRel*p.release*spikes,p.rundown?K.fRest*p.release*(averaged?spikes*settled(tr).mean:weightedSpikes(tr,t,t+dt,s.dep)):K.fRel*p.release*spikes],released=[0,0];
 const led=!!p.ledger,two=p.vesicle==='two',kc=cal(p),cp=coupled(geom,p),prof=cp?tr.profile:null,rest=cp||two||led||p.axonCost?train('tonic',0,p.membrane):null,sec=geom.sec;
 const caRef=cp?rest.profile.ca[0]:1;
 for(let i=0;i<n;i++){
  if(p.extended){
   const sites=nodes[i].region==='soma'?R.ironSites*p.nm+R.ironPerPigment*s.pigment[i]:0;
   w.fe[i]=s.freeFe[i]=freeIron(R.ironPool*p.iron,sites);
   w.gain[i]=1+R.defenseGain*p.nrf2*s.defense[i];
   const phase=phaseFactors(s.synDrop[i],p);w.phaseG[i]=phase.gsh;w.phaseP[i]=phase.protein;
   const extent=enzymeExtent(s.c[i],s.h[i],p.enzyme,dt);s.c[i]-=extent;s.h[i]-=extent;w.enzyme[i]=extent/dt;
   add('enzymeOx',w.enzyme[i],i);cyc('oxidation',w.enzyme[i],i);
  }else{w.fe[i]=p.iron;w.gain[i]=1;w.phaseG[i]=w.phaseP[i]=1;w.enzyme[i]=0;}
  const k=cp?sec[i]:-1;
  // Unified cell: somatodendritic release follows the spikes that reach this compartment, not the axonal count.
  const local=k>=0?(tr.rate>0?prof.rate[k]/tr.rate:0):1;
  const le=.011111111*(1+(p.leak-1)*stress(nodes[i])),re=exchange&&zone[i]===1?0:frac[zone[i]]*geom.rel[i]*local*(structure&&zone[i]===1?s.x[i]:1);
  if(k>=0){s.pump[i]=prof.atp[k];s.ca[i]=nodes[i].region==='axon'?1:prof.ca[k]/caRef;}
  if(two){
   // Release draws only on the releasable pool (6× the per-spike fraction of the whole store, so resting release is unchanged); the reserve refills it.
   const r6=re/U.ready,vr0=U.ready*s.v0[i],cap=vr0/U.fill0,res0=s.v0[i]-vr0;
   let ready=s.vr[i]/(1+dt*le),reserve=Math.max(0,s.v[i]-s.vr[i])/(1+dt*le);
   w.leak[i]=le*(ready+reserve);
   const gone=Math.min(ready,r6/(1+re)*ready);ready-=gone;w.rel[i]=gone/dt;
   const out0=((p.rundown&&zone[i]===1?K.fRest*settled(rest).mean:K.fRel)*rest.rate*geom.rel[i]/U.ready+.011111111)*vr0,move=Math.min(reserve,dt*out0*p.refill*(res0>0?reserve/res0:0)*Math.max(0,1-ready/cap)/(1-U.fill0));
   ready+=move;reserve-=move;s.vr[i]=ready;s.v[i]=ready+reserve;
  }else{s.v[i]/=1+dt*le+re;w.leak[i]=le*s.v[i];w.rel[i]=re*s.v[i]/dt;}
  released[zone[i]]+=w.rel[i]*volume[i];
 }
 // Well-mixed extracellular pools (D* = 322 µm²/s mixes > 20 µm per step). Backward Euler, exact for the saturable DAT term.
 const alpha=[K.alphaSnc,K.alphaStr],uptake=[0,0];
 {const B=s.ez[0]+dt*released[0]/zoneVol[0]/alpha[0],k=K.kSnc*p.dat;s.ez[0]=B/(1+dt*(k+K.kNs));uptake[0]=k*s.ez[0];}
 if(exchange){s.ez[1]=exchange.ecs;s.em[0]+=s.ez[1];s.em[1]++;}else {const B=s.ez[1]+dt*released[1]/zoneVol[1]/alpha[1],a=1+dt*K.kNs,vm=K.vmaxStr*p.dat*intact,b=a*K.kmStr+dt*vm-B;s.ez[1]=(-b+Math.sqrt(b*b+4*a*B*K.kmStr))/(2*a);s.em[0]+=s.ez[1];s.em[1]++;uptake[1]=vm*s.ez[1]/(K.kmStr+s.ez[1]);}
 for(let i=0;i<n;i++){
  const den=nodes[i].density, target=stress(nodes[i]),at=s.atp[i],z=zone[i];
  s.e[i]=s.ez[z];w.dat[i]=(exchange&&z===1?exchange.dat:alpha[z]*uptake[z])*up[i]*(structure&&z===1&&intact>0?s.x[i]/intact:1);
  const feed=1/(1+p.feedback*s.b[i]/10)*(p.cargo?s.sv[i]:1);
  // Two-pool mode: ATP acts on loading through the proton gradient, and loading slows as the store approaches capacity (75% full at rest).
  const drive=two?s.a0[i]*s.grad[i]/U.grad0*Math.max(0,1-U.fill0*s.v[i]/(s.v0[i]||1))/(1-U.fill0):at;
  w.vm[i]=1.967222*kc.vmat*p.vmat*den*drive*feed/(3+s.c[i])/(p.extended?1+s.synOlig[i]/20:1);
  w.ma[i]=.0027778*kc.mao*p.mao;
  w.ox[i]=.001*kc.ox*p.oxidation*w.fe[i];
  w.synth[i]=.0075833*den*(1+(p.load-1)*target)*1.53/(1+s.c[i]/5)*(p.cargo?s.se[i]:1);
  src[i]=w.synth[i]+w.leak[i]+w.dat[i];sink[i]=w.vm[i]+w.ma[i]+w.ox[i];
  cyc('leak',w.leak[i],i);cyc('release',w.rel[i],i);cyc('dat',w.dat[i],i);cyc('ecsLoss',exchange&&z===1?0:alpha[z]*K.kNs*s.ez[z],i);cyc('synthesis',w.synth[i],i);
 }
 solve('c',fields.c.diff);
 for(let i=0;i<n;i++){
  for(const k of ['vm','ma','ox'])w[k][i]*=s.c[i];
  s.v[i]+=dt*w.vm[i];
  if(two){const pr=U.pumpRate*p.vatpase*s.atp[i]/(s.a0[i]||1);
   // Loading is proportional to the gradient, so its proton use is taken implicitly; an explicit term oscillates at the 5 s step of the slow solver.
   const use=s.grad[i]>0?U.gradUse*w.vm[i]/(s.vm0[i]||1)/s.grad[i]:0;s.grad[i]=(s.grad[i]+dt*pr)/(1+dt*(pr+U.gradLeak+use));w.pf[i]=pr*(1-s.grad[i]);}
  add('synthesis',w.synth[i],i);add('vmat',w.vm[i],i);add('mao',w.ma[i],i);add('oxidation',w.ox[i],i);cyc('vmat',w.vm[i],i);cyc('mao',w.ma[i],i);cyc('oxidation',w.ox[i],i);
  const k=quinoneSinks(p,s.g[i],w.kq);k.qg*=w.phaseG[i];k.qp*=w.phaseP[i]*p.quinoneAdduct;w.qg[i]=k.qg;w.qy[i]=k.qy;w.qa[i]=k.qa;w.qp[i]=k.qp;w.qc[i]=k.qc;
  // Ledger: optional two-electron reduction of the quinone back to dopamine by NQO1, as a multiple of the GSH conjugation rate at 2 mM GSH. Hypothetical: NQO1's established substrate is aminochrome.
  w.qn[i]=led?p.nqoQ*w.kq.gsh*2000*p.nqo*w.gain[i]*s.nad[i]:0;
  src[i]=w.ox[i]+w.enzyme[i];sink[i]=k.qg+k.qy+k.qa+k.qp+k.qc+w.qn[i];
 }
 solve('q',fields.q.diff);
 for(let i=0;i<n;i++){
  for(const k of ['qg','qy','qa','qp','qc','qn'])w[k][i]*=s.q[i];
  s.c[i]+=dt*(w.qa[i]+w.qn[i]);add('qNQO1',w.qn[i],i);
  add('qGSH',w.qg[i],i);add('qCys',w.qy[i],i);add('qAscorbate',w.qa[i],i);add('qAdduct',w.qp[i],i);add('cyclization',w.qc[i],i);
  w.an[i]=.2*p.nqo*w.gain[i]*s.nad[i]/(1+s.a[i]);w.ag[i]=.05*p.gst*w.gain[i]*s.g[i]/2000;w.ap[i]=.02*p.adduction*p.quinoneAdduct;w.ar[i]=.001;
  src[i]=w.qc[i];sink[i]=w.an[i]+w.ag[i]+w.ap[i]+w.ar[i];
 }
 solve('a',fields.a.diff);
 for(let i=0;i<n;i++){
  for(const k of ['an','ag','ap','ar'])w[k][i]*=s.a[i];
  add('aNQO1',w.an[i],i);add('aGST',w.ag[i],i);add('aAdduct',w.ap[i],i);add('aSequester',w.ar[i],i);
  if(p.extended&&nodes[i].region==='soma')s.pigment[i]+=dt*w.ar[i];
  w.lp[i]=.001*p.adduction*p.dopalAdduct;
  // dopalHold moves the change in the protein route out of ALDH, so the DOPAL level the calibration was fitted to stays close (ALDH saturates, so not exactly).
  w.al[i]=Math.max(0,.4*kc.aldh*p.aldh-(p.dopalHold?.001*p.adduction*(p.dopalAdduct-1):0))/(1+s.l[i]/10);
  src[i]=w.ma[i];sink[i]=w.al[i]+w.lp[i];
 }
 solve('l',fields.l.diff);
 for(let i=0;i<n;i++){
  w.al[i]*=s.l[i];w.lp[i]*=s.l[i];add('aldh',w.al[i],i);add('lAdduct',w.lp[i],i);
  w.hp[i]=1.5*p.prx*w.gain[i]*s.nad[i];w.hg[i]=.4*p.gpx*w.gain[i]*s.g[i]/2000;w.hc[i]=.1*p.cat;w.hd[i]=R.fenton*w.fe[i]*p.adduction*p.peroxideDamage;
  // Unified cell: mitochondrial peroxide output follows the local Ca²⁺ signal relative to the pacemaking soma (direction: Guzman et al. 2010; gain assumed).
  const mito=(p.extended?R.mitoROS*p.mitoROS*(1+9*(1-s.mito[i])):.002*(1+4*(1-s.atp[i])))*(cp?Math.max(0,1+p.caMito*(s.ca[i]-1)):1);
  add('mitoPeroxide',mito,i);src[i]=w.ma[i]+w.ox[i]+.05*s.a[i]+mito;
  sink[i]=w.hp[i]+w.hg[i]+w.hc[i]+w.hd[i];
 }
 solve('h',fields.h.diff*p.hDiff);
 for(let i=0;i<n;i++){
  for(const k of ['hp','hg','hc','hd'])w[k][i]*=s.h[i];
  add('peroxiredoxin',w.hp[i],i);add('gpx',w.hg[i],i);add('catalase',w.hc[i],i);add('hDamage',w.hd[i],i);
  const turn=Math.log(2)/(6*3600)*p.repair*s.atp[i];
  s.bq[i]=(s.bq[i]+dt*(w.qp[i]+w.ap[i]))/(1+dt*turn);
  s.bl[i]=(s.bl[i]+dt*w.lp[i])/(1+dt*turn);
  s.bh[i]=(s.bh[i]+dt*w.hd[i])/(1+dt*turn);
  s.b[i]=s.bq[i]+s.bl[i]+s.bh[i];add('turnover',turn*s.b[i],i);if(p.cargo)s.b0[i]=(s.b0[i]+dt*s.r0[i])/(1+dt*Math.log(2)/(6*3600)*s.atp[i]);
  // Structure: lost in proportion to damage formed faster than at rest (r0, so an unstressed cell keeps its arbor; a period below the resting rate earns no credit against later damage), regrown towards 1 + gain by the plasticity drug. Exact exponential updates.
  if(structure&&(zone[i]===1||(p.dendFollow&&nodes[i].region==='dendrite'))){const k=p.plast/X.tau,goal=1+X.gain;s.x[i]*=Math.exp(-p.axonLoss*dt*Math.max(0,w.qp[i]+w.ap[i]+w.lp[i]+w.hd[i]-s.r0[i])/X.b50);if(k>0&&s.x[i]<goal)s.x[i]=goal-(goal-s.x[i])*Math.exp(-k*dt);if(drug){if(s.x[i]>1)s.x[i]=1+(s.x[i]-1)*Math.exp(-dt/P.keep);if(grow>0&&s.x[i]<goal)s.x[i]=goal-(goal-s.x[i])*Math.exp(-grow*dt);}if(p.degen>0){if(s.r0[i]>0)s.x[i]*=Math.exp(-p.degen*dt/(D.loss*86400)*Math.max(0,(w.qp[i]+w.ap[i]+w.lp[i]+w.hd[i])/s.r0[i]-1));if(s.x[i]<1)s.x[i]=1-(1-s.x[i])*Math.exp(-dt/(D.sprout*86400));}}
  const kk=cp?sec[i]:-1,mt=(p.extended?s.mito[i]:1)*(p.cargo?s.sm[i]:1),na=p.axonCost&&zone[i]===1?spikeATP(nodes[i].radius||A.rb)/U.atpPool:0,supply=.02*p.energy*mt+(kk>=0?U.headroom*p.energy*mt*rest.profile.atp[kk]/U.atpPool:0)+U.headroom*p.energy*mt*na*(na?rest.rate:0);if(na)add('atpNa',na*U.atpPool*spikes/dt,i);
  let demand=.0002*(w.vm[i]+w.synth[i]),recycle=w.hg[i];
  if(led){
   // Thiols: conjugation removes glutathione for good; peroxide only oxidizes it to GSSG, which NADPH reduces back; only de novo synthesis replaces what is lost.
   const lost=Math.max(0,2000*p.gsh-s.g[i]-2*s.gssg[i]);w.gs[i]=Math.min(L.jCys*p.jcys,L.kSyn*lost);
   const back=s.gssg[i]*(-Math.expm1(-dt*L.kGR*p.regen*w.gain[i]*s.nad[i]));s.gssg[i]-=back;w.gr[i]=recycle=back/dt;w.g0[i]=s.g[i];
   src[i]=w.gs[i]+2*w.gr[i];sink[i]=(w.qg[i]+w.ag[i]+2*w.hg[i])/Math.max(s.g[i],1e-12);
   // Two-pool mode prices what the V-ATPase actually pumps (w.pf); at rest that is loading plus a leak worth hLeak of it. One-pool mode has no gradient, so the leak share is assumed.
   const aV=L.atpPerDA*(two?(s.vm0[i]||w.vm[i])*w.pf[i]/U.gradUse:w.vm[i]+L.hLeak*p.vmat*(s.vm0[i]||w.vm[i])),aD=L.atpPerDAT*w.dat[i],aCa=L.atpPerCa*L.caSpike*(kk>=0?rest.rate*s.ca[i]:spikes/dt),aG=L.atpPerGSH*w.gs[i];
   const aM=L.maint*(['vmat','aldh','nqo','regen','gst','prx','gpx','cat'].reduce((a,k)=>a+Math.max(0,p[k]-1),0)+w.gain[i]-1);
   add('atpVmat',aV,i);add('atpDat',aD,i);add('atpCa',aCa,i);add('atpGsh',aG,i);add('atpMaint',aM,i);add('gshSynth',w.gs[i],i);add('gshRecycled',2*w.gr[i],i);
   demand=(aV+aD+aCa+aG+aM)/U.atpPool;
  }else{
   src[i]=.01*p.regen*w.gain[i]*s.nad[i]*2000*p.gsh;
   sink[i]=.01*p.regen*w.gain[i]*s.nad[i]+(w.qg[i]+w.ag[i]+2*w.hg[i])/Math.max(s.g[i],1e-12);
  }
  s.atp[i]=(s.atp[i]+dt*supply)/(1+dt*(supply+na*spikes/dt+(kk>=0?s.pump[i]/U.atpPool:0)+(p.extended?.002*(1-s.mito[i]):0)+demand+p.feedback*.005*s.b[i]));
  s.nad[i]=(s.nad[i]+dt*.02*p.regen)/(1+dt*(.02*p.regen+.0002*(w.an[i]+w.qn[i]+recycle+w.hp[i])));
 }
 solve('g',fields.g.diff);
 // The implicit step consumed sink × new GSH: book exactly that amount as disulfide and as exported conjugate.
 if(led)for(let i=0;i<n;i++){const f=s.g[i]/Math.max(w.g0[i],1e-12),x=(w.qg[i]+w.ag[i])*f;s.gssg[i]+=dt*w.hg[i]*f;s.gsx[i]+=dt*x;add('gshExport',x,i);}
 if(p.extended)for(let i=0;i<n;i++)slowStep(s,i,p,dt);
 if(p.cargo)transport(geom,s,p,dt);
}
function mean(geom,s,key,region=null){let a=0,b=0;for(let i=0;i<geom.n;i++)if(!region||geom.nodes[i].region===region){a+=s[key][i]*geom.volume[i];b+=geom.volume[i];}return b?a/b:0;}
export function metrics(geom,s,t){const m={t};for(const k of Object.keys(fields))m[k]=mean(geom,s,k,'bouton');m.esnc=s.ez[0];if(s.em[1]){m.e=s.em[0]/s.em[1];s.em.fill(0);}m.d1=m.e/(m.e+K.d1);m.d2=m.e/(m.e+K.d2);m.whole=mean(geom,s,'b');m.soma=mean(geom,s,'b','soma');m.axon=mean(geom,s,'b','axon');m.dendrite=mean(geom,s,'b','dendrite');m.x=mean(geom,s,'x','bouton');m.xd=dendMean(geom,s);for(const c of T.kinds){m['s'+c]=mean(geom,s,'s'+c,'bouton');m['m'+c]=mean(geom,s,'m'+c,'bouton');}return m;}
// Whole-arbor totals that the per-volume chemistry cannot show. length µm, boutons, volume µm³; spikeAmol: least ATP to pump out the Na⁺ of one spike over the whole arbor (amol);
// make: machinery the soma must supply relative to the 400 µm sample arbor (bouton volume ratio); transit: seconds from soma to the mean bouton and the share of each cargo that decays on the way.
export function arborBurden(geom){
 if(!geom.dx&&!geom.full)return null; // the reduced hours-to-days geometry has one bouton and no arbor to total
 let length=0,boutons=0,volume=0,spike=0,bv=0,path=0;
 for(let i=geom.real??0;i<geom.n;i++){const a=geom.nodes[i];if(a.zone!==1)continue;const m=a.mult||1;volume+=a.volume;spike+=spikeATP(a.radius||A.rb)*a.volume*1e-3;
  if(a.region==='bouton'){bv+=a.volume;path+=a.volume*(a.distance??T.arbor);boutons+=a.mult?a.volume/(Math.PI*A.rb*A.rb*A.bouton):a.len/A.bouton;}
  if(!a.side)length+=m*(a.len??0);}
 const mean=T.gap+(bv?path/bv:0),sample=Math.PI*A.rb*A.rb*A.bouton*400/A.period;
 return {length,boutons:Math.round(boutons),volume,spikeAmol:spike,make:bv/sample,path:mean,transit:Object.fromEntries(T.kinds.map(c=>{const t=mean/T.speed[c];return [c,{seconds:t,lost:1-Math.exp(-Math.log(2)/(T.half[c]*86400)*t)}];}))};
}
// Bouton values by branch order of the full-size arbor (order 0 is the trunk).
export function arborLevels(geom,s){return geom.full?geom.nodes.map((a,i)=>a.side?{level:a.level+1,branches:a.mult,...Object.fromEntries(['c','v','b','atp','x','sv','sm','se','mv','mm','me'].map(k=>[k,s[k][i]]))}:null).filter(Boolean):null;}
const initialCache=new Map();
export const clearInitial=()=>initialCache.clear();
// Pre-equilibration uses the one-pool store. With the unified cell or two-pool vesicles it runs with the chosen membrane model, so the run starts at rest.
export function initialState(geom,dt=.25,p=defaults){
 const special=coupled(geom,p)||p.vesicle==='two'||!!p.axonCost,led=p.ledger?1:0,cb=p.calibrated?1:0,q={...defaults,rundown:p.rundown?1:0,axonCost:p.axonCost?1:0,ledger:led,calibrated:cb,oxBound:cb&&p.oxBound?1:0,membrane:special?p.membrane:defaults.membrane};
 const key=geom.cell.name+':'+geom.dx+':'+dt+(geom.full?':full':'')+(p.axonCost?':na':'')+(special?':'+p.membrane:'')+(p.rundown?':rundown':'')+(led?':ledger':'')+(cb?':cal'+JSON.stringify(cal(q)):'');
 if(!initialCache.has(key)){const s=newState(geom,q),w=workspace(geom.n);
  // Calibrated preset: the store turns over in hours, so the state is first relaxed for 2 h with mean firing.
  if(cb)for(let t=-7800;t<-600;t+=5)step(geom,s,q,5,t,w,null,true);
  // Resting damage rate for the optional structure: averaged over the last 120 s, because it varies within the firing cycle.
  let m=0;for(let t=-600;t<0;t+=dt){step(geom,s,q,dt,t,w);if(t>=-120){m++;for(let i=0;i<geom.n;i++)s.r0[i]+=w.qp[i]+w.ap[i]+w.lp[i]+w.hd[i];}}
  // Reference store and loading flux of each node, used to normalize the two-pool model.
  s.v0.set(s.v);for(let i=0;i<geom.n;i++){s.vr[i]=U.ready*s.v[i];s.a0[i]=s.atp[i];s.vm0[i]=1.967222*cal(q).vmat*geom.nodes[i].density*s.atp[i]/(3+s.c[i])*s.c[i];s.r0[i]/=m;}for(const k of ['bq','bl','bh','b','em','gsx','b0'])s[k].fill(0);initialCache.set(key,s);}
 return Object.fromEntries(Object.entries(initialCache.get(key)).map(([k,v])=>[k,v.slice()]));
}
export function simulate(params={},options={}){
 const p={...defaults,...params},geom=options.geom||geometry(options.dx||2,p.neuron,p.arbor),dt=options.dt||.25;
 const s=options.initial?Object.fromEntries(Object.entries(options.initial).map(([k,v])=>[k,v.slice()])):initialState(geom,dt,p),w=workspace(geom.n);
 // All scenarios start at a common reference. GSH pool interventions act at t=0.
 for(let i=0;i<geom.n;i++)s.g[i]*=p.gsh;
 if(p.extended)initRedox(s,p,geom);
 const flux={...Object.fromEntries(sumsKeys.map(k=>[k,0])),cycle:Object.fromEntries(cycleKeys.map(k=>[k,0]))},series=[],frames=[],total=p.duration+p.recovery;
 const every=Math.max(1,Math.round(total/100/dt)),steps=Math.round(total/dt),jEnd=Math.round(p.duration/dt);let challengeEnd=null,dnEnd;
 for(let j=0;j<=steps;j++){
  // Bouton means at the exact end of the challenge, taken without resetting the extracellular interval mean.
  if(j===jEnd){dnEnd=dendScale(geom,s,p);const em=s.em.slice();challengeEnd=metrics(geom,s,j*dt);s.em.set(em);}
  if(j%every===0||j===steps){series.push(metrics(geom,s,j*dt));if(options.frames!==false)frames.push(Object.fromEntries(Object.entries(s).filter(([k])=>!['ez','em','dep','v0','vm0','a0','r0','gap','b0'].includes(k)&&(p.cargo||!/^[sm][vme]$/.test(k))).map(([k,v])=>[k,Float32Array.from(v)])));}
  if(j<steps)step(geom,s,p,dt,j*dt,w,flux);
 }
 const dn=dnEnd??dendScale(geom,s,p),tr=train(p.firing,p.drive,p.membrane,dn),base=train('tonic',0,p.membrane);
 return {params:p,series,frames,flux,challengeEnd,levels:arborLevels(geom,s),burden:arborBurden(geom),...(options.state?{state:s}:{}),final:series.at(-1),geom,dt,firing:{rate:tr.rate,atp:tr.atp,tonic:base.rate,dend:dn,start:train(p.firing,p.drive,p.membrane,dendScale(geom,null,p)).rate}};
}
export function reach(p=defaults){const g=p.gsh,D=K.Dfree*K.cyto*p.diffusion,Dh=fields.h.diff*p.diffusion*p.hDiff;return [{name:'Dopamine-o-quinone',D,k:Object.values(quinoneSinks(p,2000*g)).reduce((a,b)=>a+b,0)+(p.ledger?p.nqoQ*quinoneRates(p.ph).gsh*2000*p.nqo:0)},{name:'Aminochrome',D,k:.2*p.nqo+.05*p.gst*g+.02*p.adduction+.001},{name:'DOPAL',D,k:.4*cal(p).aldh*p.aldh+.001*p.adduction},{name:'Hydrogen peroxide',D:Dh,k:1.5*p.prx+.4*p.gpx*g+.1*p.cat+.001*p.iron*p.adduction}].map(x=>({...x,L:Math.sqrt(x.D/x.k),tau:1/x.k}));}
// Rice & Cragg (2008) Eq. 1: concentration after one vesicle released at a point into tissue with volume fraction alpha and tortuosity lambda.
// VALID ONLY FOR ONE SITE IN OTHERWISE QUIET TISSUE. Striatal uptake is linearized here (k′ = Vmax/Km), which holds where dopamine is well below Km (0.21 µM). Do not sum this kernel over
// sites to get a pulse or a train: at the micromolar levels one pulse produces, DAT is over 90% saturated and the true clearance rate Vmax/(Km+C) is many times slower than k′.
// Use slicePulse() or spikeWindow(), which keep the saturable term. quantalSaturable() solves this same release without the linearization.
export function quantal(r,t,region='str',dat=1,q=region==='str'?K.q:K.qSnc){const str=region==='str',alpha=str?K.alphaStr:K.alphaSnc,lam=str?K.lambdaStr:K.lambdaSnc,D=K.Dfree/(lam*lam),k=(str?K.vmaxStr/K.kmStr:K.kSnc)*dat+K.kNs;return q/602.2/(alpha*Math.pow(4*Math.PI*D*t,1.5))*Math.exp(-r*r/(4*D*t)-k*t);}
// The same striatal release with saturable uptake on a uniform background e0 (µM), radial finite volumes. Returns the highest total concentration at each radius.
export function quantalSaturable(radii,{q=K.q,dat=1,e0=0,linear=false,dr=.1,R=30,seconds=.3}={}){
 const D=K.Dfree/K.lambdaStr**2,n=Math.round(R/dr),t0=(3*dr)**2/(4*D),dt=.15*dr*dr/D,vol=new Float64Array(n),best=radii.map(()=>e0);let c=new Float64Array(n),w=new Float64Array(n);
 for(let i=0;i<n;i++)vol[i]=((i+1)**3-i**3)/3*dr**3;
 // Starts from the free-diffusion Gaussian at t0, when it spans a few shells; the peak at a radius reached earlier is taken from the exact solution.
 const free=(r,t)=>q/602.2/K.alphaStr/Math.pow(4*Math.PI*D*t,1.5)*Math.exp(-r*r/(4*D*t));let m=0;for(let i=0;i<n;i++){c[i]=free((i+.5)*dr,t0);m+=4*Math.PI*vol[i]*c[i];}
 for(let i=0;i<n;i++)c[i]=c[i]*q/602.2/K.alphaStr/m+e0;radii.forEach((r,j)=>{best[j]=Math.max(best[j],e0+free(r,Math.min(t0,r*r/(6*D))));});
 const held=e0?K.vmaxStr*dat*e0/(linear?K.kmStr:K.kmStr+e0)+K.kNs*e0:0; // supply that keeps the background steady
 for(let t=t0;t<seconds;t+=dt){for(let i=0;i<n;i++){const out=i<n-1?(i+1)**2*dr*(c[i+1]-c[i]):0,inn=i?i*i*dr*(c[i]-c[i-1]):0,x=c[i];w[i]=x+dt*(D*(out-inn)/vol[i]-K.vmaxStr*dat*x/(linear?K.kmStr:K.kmStr+x)-K.kNs*x+held);}
  [c,w]=[w,c];radii.forEach((r,j)=>{const x=r/dr-.5,i=Math.max(0,Math.floor(x)),v=c[i]+(c[i+1]-c[i])*(x-i);if(v>best[j])best[j]=v;});}
 return best;
}
// The slice experiment: n pulses at hz delivered to striatum that has rested, store full, no other firing. Well-mixed extracellular space, saturable uptake.
// frac: fraction of the store released by the first pulse. rundown 0 repeats the first release on every pulse. Returns the trace, the rise caused by each pulse and the highest level.
export function slicePulse({n=1,hz=10,frac=K.fRest,rundown=1,dat=1,v=K.vref,seconds=3,dt=1e-3}={}){
 const dep=new Float64Array(STP.w.length),rows=[],rises=[];let e=0,k=0,peak=0,last=0;
 for(let j=0;j<seconds/dt;j++){const t=j*dt;if(k<n&&k/hz<t+dt/2){recover(dep,k/hz-last);last=k/hz;const x=frac*(rundown?useRelease(dep):1)*v/K.alphaStr;e+=x;rises.push(x);k++;}
  if(e>peak)peak=e;rows.push({t,e});e-=dt*(K.vmaxStr*dat*e/(K.kmStr+e)+K.kNs*e);}
 return {rows,rises,peak};
}
// Spike-resolved view: membrane potential and the striatal extracellular pool at 1 ms, vesicular store held at v. Release runs down between spikes (p.rundown), starting from the pacemaker's settled state.
export function spikeWindow(p,v=K.vref,e0=.017,seconds=4){
 const da=membrane(p.membrane,dendScale(null,null,p))({duration:seconds*1000,warmup:10000,protocol:protocol(p.firing,p.drive),record:.5}),rows=[],dep=settled(train('tonic',0,p.membrane)).dep.slice();let e=e0,k=0;const dt=.001,vm=K.vmaxStr*p.dat;
 for(let j=0;j<seconds/dt;j++){const t=j*dt;while(k<da.spikes.length&&da.spikes[k]<t+dt){e+=(p.rundown?K.fRest*useRelease(dep):K.fRel)*p.release*v/K.alphaStr;k++;}recover(dep,dt);e-=dt*(vm*e/(K.kmStr+e)+K.kNs*e);if(j%5===0)rows.push({t:+t.toFixed(3),e,d1:e/(e+K.d1),d2:e/(e+K.d2)});}
 // lag: time from the first somatic spike to the next distal-axon spike (ms), multi-compartment model only.
 const lag=da.soma?(da.soma.length&&da.spikes.some(x=>x>=da.soma[0]-.002)?1000*(da.spikes.find(x=>x>=da.soma[0]-.002)-da.soma[0]):null):undefined;
 return {voltage:da.trace,ecs:rows,spikes:da.spikes,rate:da.rate,atp:da.atp,lag};
}

// Hours-to-days solver: same reaction engine, three illustrative regional volumes, mean firing.
// It is intentionally separate from the reconstructed, spike-resolved minute-scale PDE.
export const WEEKS=[4,12,24];
export function simulateSlow(params={},cfg={},options={}){
 const hours=cfg.hours??24,dt=options.dt??(hours>72?10:5);
 if(![1,6,24,72,...WEEKS.map(w=>w*168)].includes(hours)||!Number.isFinite(dt)||dt<=0||dt>10)throw Error('Unsupported slow-run duration or step');
 const total=hours*3600,geom=slowGeometry(params.arbor),p={...defaults,...params,extended:1,duration:total,recovery:0,source:'neuron'};
 const s=initialState(geom,.25,p),w=workspace(geom.n),series=[];
 initRedox(s,p,geom);s.g.forEach((_,i)=>s.g[i]*=p.gsh);
 const schedule=cfg.schedule||'constant',baseLoad=p.load;
 if(!['constant','pulse','precondition'].includes(schedule))throw Error('Unknown slow-run schedule');
 if(hours>72&&schedule!=='constant')throw Error('Runs of weeks use constant synthesis: their samples are hours apart and would miss a one-hour pulse');
 // Structure: over hours the unstressed cell's own damage rate drifts, so loss is counted against the unstressed run of the same model at the same time, not against the starting rate.
 let ref=null;if((p.axonLoss>0||p.plast>0||p.degen>0||p.cargo)&&!options.reference){const q={};for(const k of ['calibrated','oxBound','ledger','vesicle','membrane','rundown','ph','arbor','axonCost'])q[k]=p[k];ref=simulateSlow(q,{hours:Math.min(hours,72)},{dt,reference:1}).rates;}
 const rates=options.reference?[]:null;let stepNo=0,alive=1,top=0;// top: highest drug level since the last sample, so that widely spaced samples do not miss a peak
 const every=Math.max(dt,total/240);let next=0;
 for(let t=0;t<=total;){
  if(t>=next-1e-8||t===total){const m=metrics(geom,s,t);m.hour=t/3600;m.day=t/86400;m.alive=alive;if(isMulti(p.membrane)&&(p.dendrite!==1||p.dendFollow)){m.dend=dendScale(geom,s,p);m.rate=train(p.firing,p.drive,p.membrane,m.dend).rate;}if(p.drugPeak>0){m.drug=Math.max(top,drugLevel(t,p.drugPeak,p.drugEvery));m.occ=occupancy(m.drug);m.growSig=s.rx?s.rx[2]:0;top=0;}m.pigmentSoma=s.pigment[0];m.ironSoma=s.freeFe[0];series.push(m);next+=every;}
  if(t===total)break;
  // Only synthesis is pulsed: all other controls persist. Conditioning is 2× during hour 0–1;
  // the same test pulse (6–7 h) is present with or without conditioning.
  const h=t/3600;
  const load=schedule==='constant'?baseLoad:h>=6&&h<7?baseLoad:schedule==='precondition'&&h<1?2:1;
  const end=schedule==='constant'?total:Math.min(...[3600,21600,25200,total].filter(x=>x>t+1e-8));
  const stepDt=Math.min(dt,total-t,end-t);if(ref)s.r0.set(ref[Math.min(stepNo,ref.length-1)]);step(geom,s,{...p,load},stepDt,t,w,null,true);if(rates)rates.push(Float64Array.from(s.r0,(_,i)=>w.qp[i]+w.ap[i]+w.lp[i]+w.hd[i]));if(s.rx)top=Math.max(top,s.rx[0]);if(p.degen>0)alive*=Math.exp(-p.degen*stepDt/(D.die*86400)*Math.max(0,1-mean(geom,s,'x','bouton')));stepNo++;t=Math.min(total,t+stepDt);
 }
 return {params:p,levels:arborLevels(geom,s),burden:arborBurden(geom),firing:{tonic:train('tonic',0,p.membrane).rate},cfg:{hours,schedule},...(rates?{rates}:{}),series,final:series.at(-1),dt,method:(geom.full?'Soma, dendrite and 12 branch orders of the full-size arbor':'Three regional volumes')+'; mean firing; '+(p.calibrated?'VMAT2, MAO, ALDH and autoxidation rates calibrated, damage rates uncalibrated':'uncalibrated kinetics')};
}
