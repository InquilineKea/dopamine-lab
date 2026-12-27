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
export const neuronLayers=[['q','Dopamine-o-quinone','µM'],['nqo1','Aminochrome reduced by NQO1 (approximate)','µM/s'],['bq','Quinone protein adducts','µM damage equivalents'],['h','Hydrogen peroxide','µM'],['c','Cytosolic dopamine','µM'],['g','Reduced glutathione','µM'],['b','Total protein damage proxy','µM damage equivalents']];
export function layerValues(frame,key,p){if(key!=='nqo1')return frame[key];const a=frame.a,out=new Float32Array(a.length);for(let i=0;i<a.length;i++)out[i]=.2*p.nqo*a[i]/(1+a[i]);return out;}
// Log colour range over every frame: 1st to 99.9th percentile of the positive values, so a few extreme nodes do not flatten the scale.
export function layerRange(frames,key,p){const all=[];for(const f of frames){const v=layerValues(f,key,p);for(let i=0;i<v.length;i+=Math.max(1,Math.floor(v.length/400)))if(v[i]>0)all.push(v[i]);}
 if(!all.length)return [1e-9,1];all.sort((a,b)=>a-b);const lo=all[Math.floor(.01*all.length)],hi=all[Math.min(all.length-1,Math.floor(.999*all.length))];return hi>lo*1.0001?[lo,hi]:[lo/2,lo*2];}
// Node positions in µm. Reconstructed nodes carry px, py, pz; the schematic striatal arbor has drawing coordinates only and is placed in the soma's z plane.
export function positions(geom){const N=geom.nodes,r=N.slice(0,geom.real),ax=k=>{let a=r[0],b=r[0];for(const n of r){if(n[k]<a[k])a=n;if(n[k]>b[k])b=n;}return [a,b];};
 const fit=(k,pk)=>{const [a,b]=ax(k),m=b[k]>a[k]?(b[pk]-a[pk])/(b[k]-a[k]):1/geom.scale;return v=>a[pk]+(v-a[k])*m;},fx=fit('x','px'),fy=fit('y','py'),out=new Float32Array(3*N.length);
 N.forEach((n,i)=>{const real=i<geom.real;out[3*i]=real?n.px:fx(n.x);out[3*i+1]=real?n.py:fy(n.y);out[3*i+2]=real?(n.pz??0):(N[0].pz??0);});return out;}
