// Live 3-D viewer model: the same periodic 20 µm cube, diffusion, DAT uptake, release sites and Gaussian hand-off as tissue.js `trial`,
// advanced step by step so the firing rate and DAT can change while it runs. Added here: D1 and D2 occupancy in every voxel (tissue.js tracks probes only).
// Not included: the analytic near field before hand-off is not added to the voxel field (young releases are returned as points), and there is no exchange with the neuron model.
import {T,tissueDefaults,grid,diffuse,deposit,quantum} from './tissue.js';
const rng=a=>()=>{a|=0;a=a+0x6D2B79F5|0;let t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296;};
// Tonic level at which release equals saturable uptake (same expression and cap as tissue.js).
// Release averaged over the cube, µM/s.
export const releaseRate=(hz,fill=1,rel=1,sites=Math.round(Math.round(T.rho*T.L**3)*T.active))=>sites/T.L**3*Math.min(1,T.pr*rel)*quantum(fill)*hz;
// Exact level where saturable uptake equals release; none (Infinity) when release is at or above the most DAT can remove. tonicLevel below is the capped starting value tissue.js uses.
export const balanceLevel=(hz,dat=1)=>{const r=releaseRate(hz),v=T.vmax*dat;return r<v?T.km*r/(v-r):Infinity;};
export const tonicLevel=(hz,dat=1,fill=1,rel=1,sites=Math.round(Math.round(T.rho*T.L**3)*T.active))=>{const vmax=T.vmax*dat,rate=sites/T.L**3*Math.min(1,T.pr*rel)*quantum(fill)*hz;return vmax>0?T.km*rate/Math.max(vmax-rate,.05*vmax):0;};
export function liveCube({n=20,seed=1,hz=tissueDefaults.tonicHz,dat=1,fill=1,rel=1,bindEvery=5,koff1=tissueDefaults.koff1,koff2=tissueDefaults.koff2}={}){
 const R=rng(seed*7919+13),g=grid(n),dt=n<=20?4e-4:n<=26?2.5e-4:1.25e-4,hand=Math.ceil(Math.max(T.handoff,(1.5*g.dx)**2/(2*T.D))/dt-1e-9),s2=2*T.D*hand*dt;
 const na=Math.round(Math.round(T.rho*T.L**3)*T.active),sites=Array.from({length:na},()=>[R()*T.L,R()*T.L,R()*T.L]),phase=Float64Array.from(sites,()=>R());
 const c0=tonicLevel(hz,dat,fill,rel,na);g.c.fill(c0);
 const b1=new Float32Array(g.N).fill(c0/(c0+T.kd1)),b2=new Float32Array(g.N).fill(c0/(c0+T.kd2)),last=new Float32Array(na).fill(-1),kon1=koff1/T.kd1,kon2=koff2/T.kd2;
 const st={g,sites,b1,b2,last,young:[],t:0,k:0,dt,hand,emitted:0,removed:0,start:c0*T.L**3,released:0,burst:[],uptake:0};
 const fire=(i,ctl)=>{if(R()>=Math.min(1,T.pr*ctl.rel))return;const a=quantum(ctl.fill);st.young.push({i,k:st.k,amt:a});st.emitted+=a;st.released++;last[i]=st.t;};
 // Population burst: every site receives `count` spikes at `rate` Hz, as in tissue.js with sync = 1.
 st.burstNow=(count=tissueDefaults.burstN,rate=tissueDefaults.burstHz)=>{for(let j=0;j<count;j++)st.burst.push(st.t+j/rate);st.burst.sort((x,y)=>x-y);};
 st.step=(ctl={})=>{
  const c={hz,dat,fill,rel,...ctl};
  // Regular tonic firing with a fixed random phase per site: a site spikes when hz·t + phase crosses an integer. The spike count is integrated, so the rate can change mid-run.
  if(c.hz>0)for(let i=0;i<na;i++){const next=phase[i]+c.hz*dt;if(next>=1){phase[i]=next-1;fire(i,c);}else phase[i]=next;}
  while(st.burst.length&&st.burst[0]<=st.t){st.burst.shift();for(let i=0;i<na;i++)fire(i,c);}
  const taken=diffuse(g,dt,T.vmax*c.dat);st.removed+=taken;st.uptake=taken/dt/T.L**3;st.k++;st.t=st.k*dt;
  for(let j=st.young.length-1;j>=0;j--)if(st.k-st.young[j].k>=hand){deposit(g,sites[st.young[j].i],st.young[j].amt,s2);st.young.splice(j,1);}
  if(st.k%bindEvery===0){const h=bindEvery*dt,cc=g.c;for(let i=0;i<g.N;i++){const v=cc[i],k1=kon1*v+koff1,k2=kon2*v+koff2,e1=kon1*v/k1,e2=kon2*v/k2;b1[i]=e1+(b1[i]-e1)*Math.exp(-k1*h);b2[i]=e2+(b2[i]-e2)*Math.exp(-k2*h);}}
 };
 st.stats=()=>{let sum=0,max=0,s1=0,s2b=0;const cc=g.c;for(let i=0;i<g.N;i++){const v=cc[i];sum+=v;if(v>max)max=v;s1+=b1[i];s2b+=b2[i];}
  const pending=st.young.reduce((a,y)=>a+y.amt,0),mass=sum*g.dx**3+pending;
  return {t:st.t,mean:sum/g.N,max,d1:s1/g.N,d2:s2b/g.N,uptake:st.uptake,released:st.released,mass,residual:st.start+st.emitted-st.removed-mass};};
 return st;
}
// Byte encodings for the volume texture. Dopamine on a log scale between lo and hi µM; occupancy linear from 0 to 1.
export const DA_RANGE=[.005,5];
export function encode(st,layer,out=new Uint8Array(st.g.N)){
 if(layer==='da'){const a=Math.log(DA_RANGE[0]),s=255/(Math.log(DA_RANGE[1])-a),c=st.g.c;for(let i=0;i<out.length;i++){const v=c[i];out[i]=v<=DA_RANGE[0]?0:Math.min(255,(Math.log(v)-a)*s);}}
 else{const b=layer==='d1'?st.b1:st.b2;for(let i=0;i<out.length;i++)out[i]=Math.min(255,255*b[i]);}
 return out;
}
// Neuron layers drawn from the stored frames of the cell run. `nqo1` is the model's own NQO1 flux on aminochrome (model.js: 0.2·nqo·a/(1+a), without the NADPH and regional gain factors, which the frames do not carry).
export const neuronLayers=[['q','Dopamine-o-quinone','µM'],['nqo1','Aminochrome reduced by NQO1 (approximate)','µM/s'],['bq','Quinone protein adducts','µM damage equivalents'],['h','Hydrogen peroxide','µM'],['c','Cytosolic dopamine','µM'],['g','Reduced glutathione','µM'],['b','Total protein damage proxy','µM damage equivalents'],['x','Striatal arbor structure (1 = intact; changes only with the structure option)','fraction'],['sv','Vesicle machinery delivered (transport option)','ratio to unstressed'],['sm','Mitochondria delivered (transport option)','ratio to unstressed'],['se','Synthesis enzymes delivered (transport option)','ratio to unstressed'],['mv','Vesicle cargo in transit (transport option)','ratio to unstressed'],['mm','Mitochondria in transit (transport option)','ratio to unstressed'],['me','Enzyme cargo in transit (transport option)','ratio to unstressed']];
export function layerValues(frame,key,p){if(key!=='nqo1')return frame[key]||new Float32Array(frame.c.length).fill(1);const a=frame.a,out=new Float32Array(a.length);for(let i=0;i<a.length;i++)out[i]=.2*p.nqo*a[i]/(1+a[i]);return out;}
// Log colour range over every frame: 1st to 99.9th percentile of the positive values, so a few extreme nodes do not flatten the scale.
export function layerRange(frames,key,p){const all=[];for(const f of frames){const v=layerValues(f,key,p);for(let i=0;i<v.length;i+=Math.max(1,Math.floor(v.length/400)))if(v[i]>0)all.push(v[i]);}
 if(!all.length)return [1e-9,1];all.sort((a,b)=>a-b);const lo=all[Math.floor(.01*all.length)],hi=all[Math.min(all.length-1,Math.floor(.999*all.length))];return hi>lo*1.0001?[lo,hi]:[lo/2,lo*2];}
// Node positions in µm. Reconstructed nodes carry px, py, pz. The striatal arbor has no traced coordinates (the reconstructions stop in the midbrain), so its nodes are laid out here for display only:
// the model's own branching order and 2 µm node lengths, with a generated tortuous course. Each node turns a little from its parent's direction and daughters part at a branch point. It is placed beside the cell, not joined to it.
export function positions(geom,seed=7,smooth=true){const N=geom.nodes,n=N.length,real=geom.real,out=new Float32Array(3*n),R=rng(seed);
 let hi=[-1e9,-1e9,-1e9],lo=[1e9,1e9,1e9];for(let i=0;i<real;i++){const a=[N[i].px,N[i].py,N[i].pz??0];for(let k=0;k<3;k++){out[3*i+k]=a[k];lo[k]=Math.min(lo[k],a[k]);hi[k]=Math.max(hi[k],a[k]);}}
 // The tracings follow the image's pixel grid, which gives the branches a staircase outline. Three passes of neighbour averaging remove it for display; branch tips, branch points and the soma stay where they were traced.
 if(smooth){const nk=new Uint16Array(real),kid=new Int32Array(real).fill(-1);for(let i=1;i<real;i++){nk[N[i].parent]++;kid[N[i].parent]=i;}
  for(let pass=0;pass<3;pass++){const prev=out.slice(0,3*real);for(let i=1;i<real;i++){const q=N[i].parent,c=kid[i];if(nk[i]!==1||q===0)continue;for(let k=0;k<3;k++)out[3*i+k]=.25*prev[3*q+k]+.5*prev[3*i+k]+.25*prev[3*c+k];}}}
 if(real>=n)return out;
 const kids=new Uint16Array(n),dir=new Float64Array(3*n),norm=v=>{const l=Math.hypot(v[0],v[1],v[2])||1;return [v[0]/l,v[1]/l,v[2]/l];},cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],rand=()=>norm([R()-.5,R()-.5,R()-.5]);
 for(let i=real+1;i<n;i++)kids[N[i].parent]++;
 // Root: one sixth of the cell's width beyond its +x edge, at mid height and depth, heading away from the cell.
 const root=[hi[0]+(hi[0]-lo[0])/6,(lo[1]+hi[1])/2,(lo[2]+hi[2])/2],seen=new Uint16Array(n);
 for(let i=real;i<n;i++){const q=N[i].parent,first=i===real,from=first?root:[out[3*q],out[3*q+1],out[3*q+2]],d0=first?[1,0,0]:[dir[3*q],dir[3*q+1],dir[3*q+2]];let d;
  if(!first&&kids[q]>1){const side=cross(d0,rand()),sgn=seen[q]++?-1:1,t=.55+.25*R();d=norm([d0[0]*Math.cos(t)+sgn*side[0]*Math.sin(t),d0[1]*Math.cos(t)+sgn*side[1]*Math.sin(t),d0[2]*Math.cos(t)+sgn*side[2]*Math.sin(t)]);if(sgn>0)dir.set(norm(side),3*i);}
  else{const w=rand();d=norm([d0[0]+.28*w[0],d0[1]+.28*w[1],d0[2]+.28*w[2]]);}
  const L=N[i].len||geom.dx;dir[3*i]=d[0];dir[3*i+1]=d[1];dir[3*i+2]=d[2];for(let k=0;k<3;k++)out[3*i+k]=from[k]+L*d[k];}
 return out;}

// Spike times (s) of a run's train in [t0,t1): the onset spikes, then the steady block repeated every `period` (the same reading as spikesBetween in model.js).
export function spikeTimes(tr,t0,t1){const out=[];if(!tr)return out;for(const x of tr.onset)if(x>=t0&&x<t1)out.push(x);const n=tr.spikes.length;if(!n||!(tr.period>0))return out;
 for(let k=Math.max(0,Math.floor((t0-tr.start)/tr.period));tr.start+k*tr.period<t1;k++)for(const x of tr.spikes){const t=tr.start+k*tr.period+x;if(t>=t0&&t<t1)out.push(t);}return out;}
// Fraction of somatic spikes that reach each chemistry node. Known only when the 150-compartment membrane drives a cell with its own electrical compartments (geom.sec); otherwise 1 everywhere, as the model assumes.
export function spikeReach(geom,tr){const out=new Float32Array(geom.n).fill(1),r=tr?.sectionRate,sec=geom.sec;if(!r||!sec||!(r[sec[0]]>0))return out;for(let i=0;i<geom.n;i++)if(sec[i]>=0)out[i]=Math.min(1,r[sec[i]]/r[sec[0]]);return out;}
// Path length (µm) from each node back to the root of its own tree (the soma, or the first node of the detached striatal arbor), along the drawn positions.
export function pathLength(geom,P){const out=new Float32Array(geom.n);for(let i=1;i<geom.n;i++){if(i===geom.real)continue;const q=geom.parent[i];out[i]=out[q]+Math.hypot(P[3*i]-P[3*q],P[3*i+1]-P[3*q+1],P[3*i+2]-P[3*q+2]);}return out;}
// Dots that travel along the branches, outward and inward, to show microtubule transport. Their positions and speed are display only; node[j] is the compartment a dot is in, so the viewer can shade it by the model's cargo in transit when the transport option is on.
export function cargo(geom,P,count=260,seed=3){const n=geom.n,L=pathLength(geom,P),kids=new Uint16Array(n),R=rng(seed);for(let i=1;i<n;i++)if(i!==geom.real)kids[geom.parent[i]]++;
 // A dot that reaches the end of its route restarts on the same tree (cell or detached arbor), so none appears to jump between them.
 const tips=[],cum=[],split=geom.real??n;let tot=0,cut=0,totCell=0;for(let i=1;i<n;i++)if(!kids[i]&&L[i]>0){if(i<split){cut=tips.length+1;totCell=tot+L[i];}tips.push(i);tot+=L[i];cum.push(tot);}
 const pick=from=>{const cell=from<split,x=from==null?R()*tot:cell?R()*totCell:totCell+R()*(tot-totCell);let lo=from==null||cell?0:cut,hi=(from==null||!cell?cum.length:cut)-1;while(lo<hi){const m=(lo+hi)>>1;if(cum[m]<x)lo=m+1;else hi=m;}return tips[lo];};
 const N=tips.length?count:0,node=new Int32Array(N),tip=new Int32Array(N),s=new Float32Array(N),dir=new Float32Array(N),pos=new Float32Array(3*N);for(let j=0;j<N;j++){tip[j]=pick();s[j]=R()*L[tip[j]];dir[j]=R()<.5?1:-1;}
 const place=()=>{for(let j=0;j<N;j++){let a=tip[j];while(a!==0&&a!==geom.real&&L[geom.parent[a]]>s[j])a=geom.parent[a];node[j]=a;const root=a===0||a===geom.real,q=root?a:geom.parent[a],f=root||L[a]<=L[q]?1:(s[j]-L[q])/(L[a]-L[q]);for(let k=0;k<3;k++)pos[3*j+k]=P[3*q+k]+f*(P[3*a+k]-P[3*q+k]);}};
 const step=um=>{for(let j=0;j<N;j++){s[j]+=dir[j]*um;if(s[j]<0||s[j]>L[tip[j]]){tip[j]=pick(tip[j]);s[j]=dir[j]>0?0:L[tip[j]];}}place();};place();
 return {count:N,pos,dir,step,tip,s,node,length:L};}
