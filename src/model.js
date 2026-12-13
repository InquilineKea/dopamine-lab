export const defaults = {load:1, vmat:1, leak:1, dat:1, mao:1, aldh:1, nqo:1, gst:1, gsh:1, regen:1, prx:1, gpx:1, cat:1, asc:1, repair:1, energy:1, iron:1, diffusion:1, oxidation:1, adduction:1, feedback:0, source:'all', duration:300, recovery:300};
export const fields = {
 c:{label:'Cytosolic dopamine',unit:'µM',diff:200}, v:{label:'Vesicular dopamine',unit:'µM equivalent',diff:0},
 e:{label:'Extracellular dopamine',unit:'µM',diff:0}, q:{label:'Dopamine-o-quinone',unit:'µM',diff:200},
 a:{label:'Aminochrome',unit:'µM',diff:200}, l:{label:'DOPAL',unit:'µM',diff:200},
 h:{label:'Hydrogen peroxide',unit:'µM',diff:1000}, g:{label:'Reduced glutathione',unit:'µM',diff:100},
 atp:{label:'ATP availability',unit:'fraction',diff:0}, nad:{label:'NADPH availability',unit:'fraction',diff:0},
 bq:{label:'Quinone protein adducts',unit:'µM damage equivalents',diff:0}, bl:{label:'DOPAL protein adducts',unit:'µM damage equivalents',diff:0},
 bh:{label:'Oxidative protein damage',unit:'µM damage equivalents',diff:0}, b:{label:'Total protein damage proxy',unit:'µM damage equivalents',diff:0}
};
export const buffers=[['vmat','Vesicular sequestration'],['nqo','NQO1'],['gst','GST conjugation'],['gsh','GSH reserve'],['regen','GSH / NADPH regeneration'],['aldh','ALDH'],['prx','Peroxiredoxin / thioredoxin'],['gpx','Glutathione peroxidase'],['cat','Catalase'],['asc','Ascorbate'],['repair','Protein turnover']];
export function geometry(dx=2) {
 const nodes=[{parent:-1,x:105,y:210,volume:4/3*Math.PI*7**3,area:1,len:1,region:'soma',density:.5,distance:0}];
 function branch(parent,x,y,length,radius,region,boutons=false) {
  const start=nodes[parent],count=Math.ceil(length/dx),dl=length/count;
  let p=parent;
  for(let j=1;j<=count;j++){
   const bouton=boutons && (((j-.5)*dl)%20 >= 18);
   const r=bouton?.9:radius, area=Math.PI*radius**2;
   const node={parent:p,x:start.x+(x-start.x)*j/count,y:start.y+(y-start.y)*j/count,volume:Math.PI*r*r*dl,area,len:dl,region:bouton?'bouton':region,density:bouton?1.8:region==='dendrite'?.25:.65,distance:nodes[p].distance+dl};
   nodes.push(node);p=nodes.length-1;
  }return p;
 }
 branch(0,20,30,65,.9,'dendrite');branch(0,20,385,65,.9,'dendrite');branch(0,180,35,65,.7,'dendrite');
 const trunk=branch(0,330,210,150,.4,'axon');
 const b1=branch(trunk,500,105,90,.3,'axon',true),b2=branch(trunk,500,315,90,.3,'axon',true);
 branch(b1,760,35,120,.25,'axon',true);branch(b1,760,160,120,.25,'axon',true);
 branch(b2,760,265,120,.25,'axon',true);branch(b2,760,390,120,.25,'axon',true);
 const n=nodes.length,parent=new Int32Array(n),volume=new Float64Array(n),conduct=new Float64Array(n);
 nodes.forEach((a,i)=>{parent[i]=a.parent;volume[i]=a.volume;conduct[i]=a.area/a.len;});
 return {nodes,n,parent,volume,conduct,dx,totalVolume:volume.reduce((a,b)=>a+b,0)};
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
export function newState(geom){const s={};for(const k of Object.keys(fields))s[k]=blank(geom.n);s.c.fill(2);s.v.fill(80);s.e.fill(.03);s.g.fill(2000);s.atp.fill(1);s.nad.fill(1);return s;}
export function workspace(n){const w={d:blank(n),r:blank(n),w:blank(n),src:blank(n),sink:blank(n),out:blank(n)};for(const k of ['vm','ma','ox','qg','qa','qp','qc','an','ag','ap','ar','al','lp','hp','hg','hc','hd','synth','eff','dat','release','leak'])w[k]=blank(n);return w;}
const sumsKeys=['synthesis','vmat','mao','oxidation','qGSH','qAscorbate','qAdduct','cyclization','aNQO1','aGST','aAdduct','aSequester','aldh','lAdduct','peroxiredoxin','gpx','catalase','hDamage','turnover'];
export function step(geom,s,p,dt,t,w,flux=null){
 const {n,nodes,volume}=geom, {src,sink,out}=w;
 const active=t>=0 && t<p.duration;
 const stress=(node)=>!active?0:p.source==='soma'?(node.region==='soma'?1:0):p.source==='boutons'?(node.region==='bouton'?1:0):1;
 function solve(k,diff){solveTree(geom,s[k],src,sink,diff*p.diffusion,dt,out,w);s[k].set(out);}
 function add(key,x,i){if(flux)flux[key]+=x*dt*volume[i]/geom.totalVolume;}
 for(let i=0;i<n;i++){
  const den=nodes[i].density, target=stress(nodes[i]),at=s.atp[i],nad=s.nad[i],g=s.g[i]/2000;
  const le=.011111111*(1+(p.leak-1)*target), re=.0025*den;
  s.v[i]/=1+dt*(le+re);w.leak[i]=le*s.v[i];w.release[i]=re*s.v[i];
  s.e[i]+=dt*w.release[i]/.2;
  const kd=2.222222*p.dat*den/(.2+s.e[i]);
  s.e[i]/=1+dt*(kd/.2+.5);w.dat[i]=kd*s.e[i];
  const feed=1/(1+p.feedback*s.b[i]/10);
  w.vm[i]=1.967222*p.vmat*den*at*feed/(3+s.c[i]);
  w.ma[i]=.025*p.mao;
  w.ox[i]=.001*p.oxidation*p.iron;
  w.synth[i]=.075*den*(1+(p.load-1)*target)*1.5/(1+s.c[i]/5);
  src[i]=w.synth[i]+w.leak[i]+w.dat[i];sink[i]=w.vm[i]+w.ma[i]+w.ox[i];
 }
 solve('c',fields.c.diff);
 for(let i=0;i<n;i++){
  for(const k of ['vm','ma','ox'])w[k][i]*=s.c[i];
  s.v[i]+=dt*w.vm[i];add('synthesis',w.synth[i],i);add('vmat',w.vm[i],i);add('mao',w.ma[i],i);add('oxidation',w.ox[i],i);
  w.qg[i]=50*(s.g[i]/2000)*(1+p.gst);w.qa[i]=10*p.asc;w.qp[i]=2*p.adduction;w.qc[i]=.15;
  src[i]=w.ox[i];sink[i]=w.qg[i]+w.qa[i]+w.qp[i]+w.qc[i];
 }
 solve('q',fields.q.diff);
 for(let i=0;i<n;i++){
  for(const k of ['qg','qa','qp','qc'])w[k][i]*=s.q[i];
  s.c[i]+=dt*w.qa[i];
  add('qGSH',w.qg[i],i);add('qAscorbate',w.qa[i],i);add('qAdduct',w.qp[i],i);add('cyclization',w.qc[i],i);
  w.an[i]=.2*p.nqo*s.nad[i]/(1+s.a[i]);w.ag[i]=.05*p.gst*s.g[i]/2000;w.ap[i]=.02*p.adduction;w.ar[i]=.001;
  src[i]=w.qc[i];sink[i]=w.an[i]+w.ag[i]+w.ap[i]+w.ar[i];
 }
 solve('a',fields.a.diff);
 for(let i=0;i<n;i++){
  for(const k of ['an','ag','ap','ar'])w[k][i]*=s.a[i];
  add('aNQO1',w.an[i],i);add('aGST',w.ag[i],i);add('aAdduct',w.ap[i],i);add('aSequester',w.ar[i],i);
  w.al[i]=.4*p.aldh/(1+s.l[i]/10);w.lp[i]=.001*p.adduction;
  src[i]=w.ma[i];sink[i]=w.al[i]+w.lp[i];
 }
 solve('l',fields.l.diff);
 for(let i=0;i<n;i++){
  w.al[i]*=s.l[i];w.lp[i]*=s.l[i];add('aldh',w.al[i],i);add('lAdduct',w.lp[i],i);
  w.hp[i]=1.5*p.prx*s.nad[i];w.hg[i]=.4*p.gpx*s.g[i]/2000;w.hc[i]=.1*p.cat;w.hd[i]=.001*p.iron*p.adduction;
  src[i]=w.ma[i]+w.ox[i]+.05*s.a[i]+.002*(1+4*(1-s.atp[i]));
  sink[i]=w.hp[i]+w.hg[i]+w.hc[i]+w.hd[i];
 }
 solve('h',fields.h.diff);
 for(let i=0;i<n;i++){
  for(const k of ['hp','hg','hc','hd'])w[k][i]*=s.h[i];
  add('peroxiredoxin',w.hp[i],i);add('gpx',w.hg[i],i);add('catalase',w.hc[i],i);add('hDamage',w.hd[i],i);
  const turn=Math.log(2)/(6*3600)*p.repair*s.atp[i];
  s.bq[i]=(s.bq[i]+dt*(w.qp[i]+w.ap[i]))/(1+dt*turn);
  s.bl[i]=(s.bl[i]+dt*w.lp[i])/(1+dt*turn);
  s.bh[i]=(s.bh[i]+dt*w.hd[i])/(1+dt*turn);
  s.b[i]=s.bq[i]+s.bl[i]+s.bh[i];add('turnover',turn*s.b[i],i);
  src[i]=.01*p.regen*s.nad[i]*2000*p.gsh;
  sink[i]=.01*p.regen*s.nad[i]+(w.qg[i]+w.ag[i]+2*w.hg[i])/Math.max(s.g[i],1e-12);
  const supply=.02*p.energy;
  s.atp[i]=(s.atp[i]+dt*supply)/(1+dt*(supply+.0002*(w.vm[i]+w.synth[i])+p.feedback*.005*s.b[i]));
  s.nad[i]=(s.nad[i]+dt*.02*p.regen)/(1+dt*(.02*p.regen+.0002*(w.an[i]+w.hg[i]+w.hp[i])));
 }
 solve('g',fields.g.diff);
}
function mean(geom,s,key,region=null){let a=0,b=0;for(let i=0;i<geom.n;i++)if(!region||geom.nodes[i].region===region){a+=s[key][i]*geom.volume[i];b+=geom.volume[i];}return b?a/b:0;}
export function metrics(geom,s,t){const m={t};for(const k of ['c','v','e','q','a','l','h','g','b','bq','bl','bh','atp','nad'])m[k]=mean(geom,s,k,'bouton');m.whole=mean(geom,s,'b');m.soma=mean(geom,s,'b','soma');m.axon=mean(geom,s,'b','axon');m.dendrite=mean(geom,s,'b','dendrite');return m;}
const initialCache=new Map();
export function initialState(geom,dt=.25){
 const key=geom.dx+':'+dt;
 if(!initialCache.has(key)){const s=newState(geom),w=workspace(geom.n);for(let t=-1200;t<0;t+=dt)step(geom,s,defaults,dt,t,w);for(const k of ['bq','bl','bh','b'])s[k].fill(0);initialCache.set(key,s);}
 return Object.fromEntries(Object.entries(initialCache.get(key)).map(([k,v])=>[k,v.slice()]));
}
export function simulate(params={},options={}){
 const p={...defaults,...params},geom=options.geom||geometry(options.dx||2),dt=options.dt||.25;
 const s=options.initial?Object.fromEntries(Object.entries(options.initial).map(([k,v])=>[k,v.slice()])):initialState(geom,dt),w=workspace(geom.n);
 // All scenarios start at a common reference. GSH pool interventions act at t=0.
 for(let i=0;i<geom.n;i++)s.g[i]*=p.gsh;
 const flux=Object.fromEntries(sumsKeys.map(k=>[k,0])),series=[],frames=[],total=p.duration+p.recovery;
 const every=Math.max(1,Math.round(total/100/dt)),steps=Math.round(total/dt);
 for(let j=0;j<=steps;j++){
  if(j%every===0||j===steps){series.push(metrics(geom,s,j*dt));if(options.frames!==false)frames.push(Object.fromEntries(Object.entries(s).map(([k,v])=>[k,Float32Array.from(v)])));}
  if(j<steps)step(geom,s,p,dt,j*dt,w,flux);
 }
 return {params:p,series,frames,flux,final:series.at(-1),geom,dt};
}
export function reach(p=defaults){const g=p.gsh;return [{name:'Dopamine-o-quinone',D:200*p.diffusion,k:50*g*(1+p.gst)+10*p.asc+2*p.adduction+.15},{name:'Aminochrome',D:200*p.diffusion,k:.2*p.nqo+.05*p.gst*g+.02*p.adduction+.001},{name:'DOPAL',D:200*p.diffusion,k:.4*p.aldh+.001*p.adduction},{name:'Hydrogen peroxide',D:1000*p.diffusion,k:1.5*p.prx+.4*p.gpx*g+.1*p.cat+.001*p.iron*p.adduction}].map(x=>({...x,L:Math.sqrt(x.D/x.k),tau:1/x.k}));}
