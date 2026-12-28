// 3-D viewer (WebGL2). Two scenes: the striatal cube advanced live by viewer3d.js, and the neuron of the current run coloured by its stored frames.
import React,{useState,useRef,useEffect,useMemo} from 'react';
import {Button} from '@devin/ds-kit';
import {T} from './tissue.js';
import {liveCube,balanceLevel,encode,DA_RANGE,neuronLayers,layerValues,layerRange,positions,spikeTimes,spikeReach,pathLength,cargo} from './viewer3d.js';
const fmt=x=>!Number.isFinite(x)?'—':x!==0&&Math.abs(x)<1e-3?x.toExponential(1):x.toLocaleString('en-US',{maximumSignificantDigits:3});
const STOPS=[[.02,.03,.10],[.10,.22,.55],[.10,.62,.66],[.95,.80,.25],[1,.98,.90]];
const css=`linear-gradient(90deg,${STOPS.map(c=>`rgb(${c.map(v=>Math.round(255*v)).join(',')})`).join(',')})`;
// The neuron uses the ramp from 0.18 upward, so its lowest values stay visible against the dark background.
const rampAt=t=>{const x=Math.max(0,Math.min(1,t))*4,i=Math.min(3,Math.floor(x));return `rgb(${STOPS[i].map((v,k)=>Math.round(255*(v+(STOPS[i+1][k]-v)*(x-i)))).join(',')})`;},cssN=`linear-gradient(90deg,${Array.from({length:9},(_,i)=>rampAt(.18+.82*i/8)).join(',')})`;
const RAMP=`vec3 ramp(float t){t=clamp(t,0.,1.)*4.;vec3 c[5]=vec3[5](${STOPS.map(c=>`vec3(${c.map(v=>v.toFixed(3)).join(',')})`).join(',')});int i=int(min(floor(t),3.));return mix(c[i],c[i+1],t-float(i));}`;
const VOL_VS=`#version 300 es
in vec2 a;out vec2 n;void main(){n=a;gl_Position=vec4(a,0.,1.);}`;
const VOL_FS=`#version 300 es
precision highp float;precision highp sampler3D;in vec2 n;uniform mat4 inv;uniform sampler3D tex;uniform float gain;uniform float floorV;out vec4 o;${RAMP}
void main(){vec4 a=inv*vec4(n,-1.,1.),b=inv*vec4(n,1.,1.);vec3 ro=a.xyz/a.w,rd=normalize(b.xyz/b.w-ro);rd+=vec3(equal(rd,vec3(0.)))*1e-6;
 vec3 t0=-ro/rd,t1=(1.-ro)/rd,mn=min(t0,t1),mx=max(t0,t1);float tn=max(max(mn.x,mn.y),max(mn.z,0.)),tf=min(mx.x,min(mx.y,mx.z));if(tf<=tn){o=vec4(0.);return;}
 float dt=(tf-tn)/72.,al=0.;vec3 col=vec3(0.);
 for(int i=0;i<72;i++){vec3 p=ro+rd*(tn+(float(i)+.5)*dt);float v=texture(tex,p).r,w=max(0.,v-floorV)/(1.-floorV),k=1.-exp(-gain*w*w*dt);col+=(1.-al)*k*ramp(v);al+=(1.-al)*k;}
 o=vec4(col,al);}`;
const LINE_VS=`#version 300 es
in vec3 a;uniform mat4 mvp;void main(){gl_Position=mvp*vec4(a,1.);}`;
const LINE_FS=`#version 300 es
precision mediump float;uniform vec4 color;out vec4 o;void main(){o=color;}`;
const PT_VS=`#version 300 es
in vec3 a;in float size;in float val;in float dist;in float gain;in float keep;uniform mat4 mvp;uniform float pxPerUnit;uniform float minPx;uniform float lift;uniform float ages[8];uniform float wave;out float v;out float w;out float g;void main(){g=0.;for(int k=0;k<8;k++){float t=ages[k]-dist*wave;if(t>=0.)g=max(g,exp(-t/.08));}g*=gain;gl_Position=mvp*vec4(a,1.);gl_Position.z+=lift*size*.5;gl_PointSize=max(minPx,size*pxPerUnit/gl_Position.w)*keep;v=val;w=gl_Position.w;}`;
const PT_FS=`#version 300 es
precision mediump float;in float v;in float w;in float g;uniform float mode;uniform vec2 fog;out vec4 o;${RAMP}
void main(){vec2 d=gl_PointCoord-.5;float r=length(d);if(r>.5)discard;if(mode<.5){float k=smoothstep(.5,.1,r);o=vec4(mix(vec3(.35,.45,.52),vec3(1.,.95,.7),v)*k*(.35+.65*v),k*(.35+.65*v));}
 else{float l=.45+.55*sqrt(max(0.,1.-4.*r*r));o=vec4(mix(ramp(.18+.82*v)*l*mix(1.,.6,clamp((w-fog.x)/(fog.y-fog.x),0.,1.)),vec3(1.,.97,.85)*(.55+.45*l),.9*g),1.);}}`;
// Each segment is a screen-facing strip from node p to node q, shaded across its width as a cylinder; a lit disc at every node rounds the joints and draws the boutons and the soma.
const SEG_VS=`#version 300 es
in vec3 p;in vec3 q;in float side;in float across;in float rad;in float val;in float dist;in float gain;in float keep;uniform mat4 mvp;uniform vec2 view;uniform float pxPerUnit;uniform float ages[8];uniform float wave;out float v;out float u;out float w;out float g;
void main(){vec4 P=mvp*vec4(p,1.),Q=mvp*vec4(q,1.);vec2 d=(Q.xy/Q.w-P.xy/P.w)*view;float l=length(d);vec2 nr=l>1e-5?vec2(-d.y,d.x)/l:vec2(1.,0.);
 float px=max(.75,rad*pxPerUnit/P.w)*keep;gl_Position=P;gl_Position.xy+=nr*side*px*2./view*P.w;v=val;u=across;w=P.w;g=0.;for(int k=0;k<8;k++){float a=ages[k]-dist*wave;if(a>=0.)g=max(g,exp(-a/.08));}g*=gain;}`;
const SEG_FS=`#version 300 es
precision mediump float;in float v;in float u;in float w;in float g;uniform vec2 fog;out vec4 o;${RAMP}
void main(){float l=.45+.55*sqrt(max(0.,1.-u*u));o=vec4(mix(ramp(.18+.82*v)*l*mix(1.,.6,clamp((w-fog.x)/(fog.y-fog.x),0.,1.)),vec3(1.,.97,.85)*(.55+.45*l),.9*g),1.);}`;
const mul=(a,b)=>{const o=new Float32Array(16);for(let c=0;c<4;c++)for(let r=0;r<4;r++){let s=0;for(let k=0;k<4;k++)s+=a[k*4+r]*b[c*4+k];o[c*4+r]=s;}return o;};
const persp=(fov,asp,n,f)=>{const t=1/Math.tan(fov/2),o=new Float32Array(16);o[0]=t/asp;o[5]=t;o[10]=(f+n)/(n-f);o[11]=-1;o[14]=2*f*n/(n-f);return o;};
const look=(e,c)=>{const z=[e[0]-c[0],e[1]-c[1],e[2]-c[2]],zl=Math.hypot(...z);z.forEach((_,i)=>z[i]/=zl);const up=[0,1,0],x=[up[1]*z[2]-up[2]*z[1],up[2]*z[0]-up[0]*z[2],up[0]*z[1]-up[1]*z[0]],xl=Math.hypot(...x);x.forEach((_,i)=>x[i]/=xl);
 const y=[z[1]*x[2]-z[2]*x[1],z[2]*x[0]-z[0]*x[2],z[0]*x[1]-z[1]*x[0]],d=v=>-(v[0]*e[0]+v[1]*e[1]+v[2]*e[2]);return new Float32Array([x[0],y[0],z[0],0,x[1],y[1],z[1],0,x[2],y[2],z[2],0,d(x),d(y),d(z),1]);};
function invert(m){const a=Array.from(m),n=4,I=[1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1],A=(r,c)=>c*4+r;
 for(let c=0;c<n;c++){let pv=c;for(let r=c+1;r<n;r++)if(Math.abs(a[A(r,c)])>Math.abs(a[A(pv,c)]))pv=r;for(let k=0;k<n;k++){[a[A(c,k)],a[A(pv,k)]]=[a[A(pv,k)],a[A(c,k)]];[I[A(c,k)],I[A(pv,k)]]=[I[A(pv,k)],I[A(c,k)]];}
  const d=a[A(c,c)]||1e-12;for(let k=0;k<n;k++){a[A(c,k)]/=d;I[A(c,k)]/=d;}
  for(let r=0;r<n;r++)if(r!==c){const f=a[A(r,c)];for(let k=0;k<n;k++){a[A(r,k)]-=f*a[A(c,k)];I[A(r,k)]-=f*I[A(c,k)];}}}
 return new Float32Array(I);}
function program(gl,vs,fs){const mk=(t,s)=>{const sh=gl.createShader(t);gl.shaderSource(sh,s);gl.compileShader(sh);if(!gl.getShaderParameter(sh,gl.COMPILE_STATUS))throw new Error(gl.getShaderInfoLog(sh));return sh;},p=gl.createProgram();
 gl.attachShader(p,mk(gl.VERTEX_SHADER,vs));gl.attachShader(p,mk(gl.FRAGMENT_SHADER,fs));gl.linkProgram(p);if(!gl.getProgramParameter(p,gl.LINK_STATUS))throw new Error(gl.getProgramInfoLog(p));
 const u={},a={};for(let i=0;i<gl.getProgramParameter(p,gl.ACTIVE_UNIFORMS);i++){const n=gl.getActiveUniform(p,i).name;u[n]=gl.getUniformLocation(p,n);}
 for(let i=0;i<gl.getProgramParameter(p,gl.ACTIVE_ATTRIBUTES);i++){const n=gl.getActiveAttrib(p,i).name;a[n]=gl.getAttribLocation(p,n);}return {p,u,a};}
const BOX=(()=>{const c=[],e=[[0,1],[2,3],[4,5],[6,7],[0,2],[1,3],[4,6],[5,7],[0,4],[1,5],[2,6],[3,7]];for(const [i,j] of e)for(const k of [i,j])c.push(k&1,(k>>1)&1,(k>>2)&1);return new Float32Array(c);})();
const cubeLayers=[['da','Extracellular dopamine',`${DA_RANGE[0]} to ${DA_RANGE[1]} µM, log scale`],['d1','D1 receptor occupancy','0 to 1'],['d2','D2 receptor occupancy','0 to 1']];
const speeds=[[1,'Real time'],[.25,'¼ speed'],[.05,'1/20 speed'],[.01,'1/100 speed']];
// Spikes of the last 4 s of the firing clock, newest at the right.
function drawRaster(cv,fr){const dpr=Math.min(2,window.devicePixelRatio||1),w=Math.round(cv.clientWidth*dpr),h=Math.round(cv.clientHeight*dpr);if(!w||!h)return;if(cv.width!==w||cv.height!==h){cv.width=w;cv.height=h;}
 const g=cv.getContext('2d');g.clearRect(0,0,w,h);g.fillStyle='rgba(120,150,170,.18)';g.fillRect(0,h-dpr,w,dpr);g.fillStyle='#f5e9b8';for(const x of fr.recent){const a=fr.t-x;if(a<=4)g.fillRect(Math.round(w*(1-a/4))-dpr,2*dpr,2*dpr,h-4*dpr);}}
export function Viewer3DTab({run,p,busy,onDat}){
 const canvas=useRef(null),S=useRef({}),[scene,setScene]=useState('cube'),[layer,setLayer]=useState('da'),[nLayer,setNLayer]=useState('q'),[playing,setPlaying]=useState(true),[speed,setSpeed]=useState(.25),[nSpeed,setNSpeed]=useState(1),[showFire,setShowFire]=useState(true),[showCargo,setShowCargo]=useState(true),raster=useRef(null),[rate,setRate]=useState(null);
 const [hz,setHz]=useState(()=>Math.round(10*Math.min(20,run?.firing?.tonic||4))/10),[block,setBlock]=useState(()=>Math.round(100*Math.max(0,Math.min(1,1-(p?.dat??1))))),[stats,setStats]=useState(null),[frame,setFrame]=useState(0),[err,setErr]=useState(null),[seed,setSeed]=useState(1);
 const ctl=useRef({});ctl.current={scene,layer,nLayer,playing,speed,nSpeed,showFire,showCargo,hz,dat:1-block/100,frame};S.current.raster=raster.current;
 useEffect(()=>{const id=setInterval(()=>{const f=S.current.fire;if(f)setRate(f.recent.filter(x=>f.t-x<=2).length/2);},250);return ()=>clearInterval(id);},[]);
 const more=x=>x.toLocaleString('en-US',{maximumSignificantDigits:6}),ends=r=>fmt(r[0])===fmt(r[1])?r.map(more):r.map(fmt);
 const frames=run?.frames||[],range=useMemo(()=>frames.length?layerRange(frames,nLayer,run.params):[1e-9,1],[run,nLayer]),fi=Math.min(frame,Math.max(0,frames.length-1));
 // GL setup, once.
 useEffect(()=>{const cv=canvas.current,gl=cv.getContext('webgl2',{antialias:true,alpha:false});if(!gl){setErr('This browser does not provide WebGL2, which the 3-D viewer needs.');return;}
  const s=S.current;let raf=0,dead=false;
  try{s.vol=program(gl,VOL_VS,VOL_FS);s.line=program(gl,LINE_VS,LINE_FS);s.pt=program(gl,PT_VS,PT_FS);s.seg=program(gl,SEG_VS,SEG_FS);}catch(e){setErr('The 3-D shaders did not compile: '+e.message);return;}
  const buf=(d,usage=gl.STATIC_DRAW)=>{const b=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,b);gl.bufferData(gl.ARRAY_BUFFER,d,usage);return b;};
  s.gl=gl;s.quad=buf(new Float32Array([-1,-1,3,-1,-1,3]));s.box=buf(BOX);s.tex=gl.createTexture();gl.bindTexture(gl.TEXTURE_3D,s.tex);for(const k of [gl.TEXTURE_MIN_FILTER,gl.TEXTURE_MAG_FILTER])gl.texParameteri(gl.TEXTURE_3D,k,gl.LINEAR);
  // Repeat: the cube is periodic, so the texture wraps the same way.
  for(const k of [gl.TEXTURE_WRAP_S,gl.TEXTURE_WRAP_T,gl.TEXTURE_WRAP_R])gl.texParameteri(gl.TEXTURE_3D,k,gl.REPEAT);gl.pixelStorei(gl.UNPACK_ALIGNMENT,1);
  s.sitePos=gl.createBuffer();s.siteVal=gl.createBuffer();s.siteSize=gl.createBuffer();s.cam={cube:{yaw:.7,pitch:.45,dist:2.6},neuron:{yaw:0,pitch:0,dist:1}};
  const fit=()=>{const dpr=Math.min(2,window.devicePixelRatio||1),w=Math.max(1,Math.round(cv.clientWidth*dpr)),h=Math.max(1,Math.round(cv.clientHeight*dpr));if(cv.width!==w||cv.height!==h){cv.width=w;cv.height=h;}};
  const ro=new ResizeObserver(fit);ro.observe(cv);fit();
  let drag=null;const down=e=>{drag=[e.clientX,e.clientY];cv.setPointerCapture(e.pointerId);},move=e=>{if(!drag)return;const c=s.cam[ctl.current.scene];c.yaw-=(e.clientX-drag[0])*.008;c.pitch=Math.max(-1.5,Math.min(1.5,c.pitch+(e.clientY-drag[1])*.008));drag=[e.clientX,e.clientY];},up=()=>{drag=null;};
  const wheel=e=>{e.preventDefault();const c=s.cam[ctl.current.scene];c.dist=Math.max(.15,Math.min(8,c.dist*Math.exp(e.deltaY*.0012)));};
  cv.addEventListener('pointerdown',down);cv.addEventListener('pointermove',move);cv.addEventListener('pointerup',up);cv.addEventListener('pointercancel',up);cv.addEventListener('wheel',wheel,{passive:false});
  const bytes=new Uint8Array(8000);let lastT=performance.now(),debt=0,lastStat=0,lastFrame=0;
  const attr=(loc,b,size)=>{if(loc<0)return;gl.bindBuffer(gl.ARRAY_BUFFER,b);gl.enableVertexAttribArray(loc);gl.vertexAttribPointer(loc,size,gl.FLOAT,false,0,0);},konst=(loc,v)=>{if(loc<0)return;gl.disableVertexAttribArray(loc);gl.vertexAttrib1f(loc,v);},quiet=new Float32Array(8).fill(1e6);
  const draw=now=>{if(dead)return;raf=requestAnimationFrame(draw);const c=ctl.current,el=Math.min(.1,(now-lastT)/1000);lastT=now;fit();
   const W=cv.width,H=cv.height,cam=s.cam[c.scene];gl.viewport(0,0,W,H);gl.clearColor(.035,.05,.07,1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
   const R=c.scene==='cube'?1:(s.radius||1),ctr=c.scene==='cube'?[.5,.5,.5]:(s.center||[0,0,0]),d=cam.dist*R*(c.scene==='cube'?1:2.6)*Math.max(1,H/W),eye=[ctr[0]+d*Math.cos(cam.pitch)*Math.sin(cam.yaw),ctr[1]+d*Math.sin(cam.pitch),ctr[2]+d*Math.cos(cam.pitch)*Math.cos(cam.yaw)];
   const fov=.7,P=persp(fov,W/H,d*.02,d+R*4),mvp=mul(P,look(eye,ctr)),pxPerUnit=H/(2*Math.tan(fov/2));
   if(c.scene==='cube'&&s.sim){const sim=s.sim;
    if(c.playing){debt+=el*c.speed/sim.dt;const t0=performance.now();let n=Math.floor(debt);debt-=n;while(n-->0){sim.step({hz:c.hz,dat:c.dat});if(performance.now()-t0>14){debt=0;break;}}}
    encode(sim,c.layer,bytes);gl.activeTexture(gl.TEXTURE0);gl.bindTexture(gl.TEXTURE_3D,s.tex);gl.texImage3D(gl.TEXTURE_3D,0,gl.R8,20,20,20,0,gl.RED,gl.UNSIGNED_BYTE,bytes);
    gl.disable(gl.DEPTH_TEST);gl.enable(gl.BLEND);gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
    gl.useProgram(s.line.p);gl.uniformMatrix4fv(s.line.u.mvp,false,mvp);gl.uniform4f(s.line.u.color,.22,.3,.36,1);attr(s.line.a.a,s.box,3);gl.drawArrays(gl.LINES,0,24);
    gl.useProgram(s.vol.p);gl.uniformMatrix4fv(s.vol.u.inv,false,invert(mvp));gl.uniform1i(s.vol.u.tex,0);gl.uniform1f(s.vol.u.gain,c.layer==='da'?14:c.layer==='d1'?60:5);gl.uniform1f(s.vol.u.floorV,c.layer==='da'?.3:0);attr(s.vol.a.a,s.quad,2);gl.drawArrays(gl.TRIANGLES,0,3);
    // Release sites: grey at rest, bright for 30 ms (of model time) after a release.
    const v=s.siteV;for(let i=0;i<v.length;i++)v[i]=sim.last[i]<0?0:Math.exp(-(sim.t-sim.last[i])/.03);gl.bindBuffer(gl.ARRAY_BUFFER,s.siteVal);gl.bufferData(gl.ARRAY_BUFFER,v,gl.DYNAMIC_DRAW);
    gl.useProgram(s.pt.p);gl.uniformMatrix4fv(s.pt.u.mvp,false,mvp);gl.uniform1f(s.pt.u.pxPerUnit,pxPerUnit);gl.uniform1f(s.pt.u.minPx,3);gl.uniform1f(s.pt.u.mode,0);gl.uniform1f(s.pt.u.lift,0);gl.uniform2f(s.pt.u.fog,0,1e9);konst(s.pt.a.dist,0);konst(s.pt.a.gain,0);konst(s.pt.a.keep,1);attr(s.pt.a.a,s.sitePos,3);attr(s.pt.a.size,s.siteSize,1);attr(s.pt.a.val,s.siteVal,1);gl.drawArrays(gl.POINTS,0,v.length);
    if(now-lastStat>200){lastStat=now;setStats(sim.stats());}
   }
   if(c.scene==='neuron'&&s.segN){gl.enable(gl.DEPTH_TEST);gl.disable(gl.BLEND);
    // Live firing: the run's own spike train replayed on a clock. Each spike lights the cell from the soma outward; the flash lasts about 0.1 s and takes 50 ms to reach the farthest tip so that it can be seen (neither is a model quantity).
    const fr=s.fire;if(fr&&c.playing){const t1=fr.t+el*c.nSpeed;for(const x of spikeTimes(fr.train,fr.t,t1))fr.recent.push(x);fr.t=t1;while(fr.recent.length&&fr.t-fr.recent[0]>6)fr.recent.shift();}
    const ages=new Float32Array(quiet);if(fr&&c.showFire){const r=fr.recent.slice(-8);for(let k=0;k<r.length;k++)ages[k]=(fr.t-r[k])/c.nSpeed;}const wave=.05/(s.maxLen||1);
    if(fr&&s.raster)drawRaster(s.raster,fr);
    // Node discs first, without depth, so the shaded strips cover them along a branch and they show only at bends, tips and boutons; the soma is drawn again last, one radius nearer the camera in depth, so it covers the branch ends that run to its centre but not geometry in front of it.
    gl.disable(gl.DEPTH_TEST);
    gl.useProgram(s.pt.p);gl.uniformMatrix4fv(s.pt.u.mvp,false,mvp);gl.uniform1f(s.pt.u.pxPerUnit,pxPerUnit);gl.uniform1f(s.pt.u.minPx,1.5);gl.uniform1f(s.pt.u.mode,1);gl.uniform1f(s.pt.u.lift,0);gl.uniform2f(s.pt.u.fog,d-R,d+R);gl.uniform1fv(s.pt.u['ages[0]'],ages);gl.uniform1f(s.pt.u.wave,wave);attr(s.pt.a.dist,s.nodeD,1);attr(s.pt.a.gain,s.nodeG,1);attr(s.pt.a.keep,s.nodeK,1);attr(s.pt.a.a,s.nodeP,3);attr(s.pt.a.size,s.nodeS,1);attr(s.pt.a.val,s.nodeV,1);gl.drawArrays(gl.POINTS,0,s.nodeN);
    gl.enable(gl.DEPTH_TEST);
    gl.useProgram(s.seg.p);gl.uniformMatrix4fv(s.seg.u.mvp,false,mvp);gl.uniform2f(s.seg.u.view,W,H);gl.uniform1f(s.seg.u.pxPerUnit,pxPerUnit);gl.uniform2f(s.seg.u.fog,d-R,d+R);gl.uniform1fv(s.seg.u['ages[0]'],ages);gl.uniform1f(s.seg.u.wave,wave);attr(s.seg.a.dist,s.segD,1);attr(s.seg.a.gain,s.segG,1);attr(s.seg.a.keep,s.segK,1);
    attr(s.seg.a.p,s.segP,3);attr(s.seg.a.q,s.segQ,3);attr(s.seg.a.side,s.segS,1);attr(s.seg.a.across,s.segU,1);attr(s.seg.a.rad,s.segR,1);attr(s.seg.a.val,s.segV,1);gl.drawArrays(gl.TRIANGLES,0,6*s.segN);
    gl.useProgram(s.pt.p);gl.uniform1f(s.pt.u.lift,P[10]);attr(s.pt.a.dist,s.nodeD,1);attr(s.pt.a.gain,s.nodeG,1);attr(s.pt.a.keep,s.nodeK,1);attr(s.pt.a.a,s.nodeP,3);attr(s.pt.a.size,s.nodeS,1);attr(s.pt.a.val,s.nodeV,1);gl.drawArrays(gl.POINTS,0,1);gl.disable(gl.DEPTH_TEST);
    // Transport dots (illustration only): drawn over the cell at 30 µm/s so that the movement is visible.
    if(c.showCargo&&s.cargo?.count){const cg=s.cargo;if(c.playing)cg.step(30*el);
     // Transport option on: an outward dot is as bright as the model's cargo in transit in its compartment (mean of the three classes, ratio to unstressed, capped at 1).
     if(s.cargoF){const F=s.cargoF,v=s.cargoVal;for(let j=0;j<cg.count;j++){const i=cg.node[j];v[j]=cg.dir[j]>0?.12+.88*Math.min(1,(F.mv[i]+F.mm[i]+F.me[i])/3):.35;}gl.bindBuffer(gl.ARRAY_BUFFER,s.cargoS2);gl.bufferData(gl.ARRAY_BUFFER,v,gl.DYNAMIC_DRAW);}gl.bindBuffer(gl.ARRAY_BUFFER,s.cargoP);gl.bufferData(gl.ARRAY_BUFFER,cg.pos,gl.DYNAMIC_DRAW);gl.enable(gl.BLEND);gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
     gl.uniform1f(s.pt.u.mode,0);gl.uniform1f(s.pt.u.lift,0);gl.uniform1f(s.pt.u.minPx,3);konst(s.pt.a.dist,0);konst(s.pt.a.gain,0);konst(s.pt.a.keep,1);attr(s.pt.a.a,s.cargoP,3);attr(s.pt.a.size,s.cargoS,1);attr(s.pt.a.val,s.cargoF?s.cargoS2:s.cargoV,1);gl.drawArrays(gl.POINTS,0,cg.count);gl.disable(gl.BLEND);}
    if(c.playing&&s.frames>1&&now-lastFrame>90){lastFrame=now;setFrame(f=>(f+1)%s.frames);}
   }
  };
  s.ready=true;raf=requestAnimationFrame(draw);
  return ()=>{dead=true;cancelAnimationFrame(raf);ro.disconnect();cv.removeEventListener('pointerdown',down);cv.removeEventListener('pointermove',move);cv.removeEventListener('pointerup',up);cv.removeEventListener('pointercancel',up);cv.removeEventListener('wheel',wheel);S.current={};};
 },[]);
 // (Re)start the cube.
 useEffect(()=>{const s=S.current;if(!s.gl)return;const gl=s.gl,sim=liveCube({seed,hz,dat:1-block/100});s.sim=sim;s.siteV=new Float32Array(sim.sites.length);
  gl.bindBuffer(gl.ARRAY_BUFFER,s.sitePos);gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(sim.sites.flatMap(x=>x.map(v=>v/T.L))),gl.STATIC_DRAW);
  gl.bindBuffer(gl.ARRAY_BUFFER,s.siteSize);gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(sim.sites.length).fill(.012),gl.STATIC_DRAW);setStats(sim.stats());},[seed,err]);
 // Neuron geometry from the run.
 useEffect(()=>{const s=S.current;if(!s.gl||!run?.geom)return;const gl=s.gl,g=run.geom,P=positions(g),n=g.n,segs=n-1,p3=new Float32Array(18*segs),q3=new Float32Array(18*segs),sd=new Float32Array(6*segs),rd=new Float32Array(6*segs),uu=new Float32Array(6*segs),vn=new Uint32Array(6*segs);
  let lo=[1e9,1e9,1e9],hi=[-1e9,-1e9,-1e9];for(let i=0;i<n;i++)for(let k=0;k<3;k++){lo[k]=Math.min(lo[k],P[3*i+k]);hi[k]=Math.max(hi[k],P[3*i+k]);}
  s.center=lo.map((v,k)=>(v+hi[k])/2);s.radius=Math.max(1,Math.hypot(...lo.map((v,k)=>hi[k]-v))/2);
  for(let i=1;i<n;i++){const a=i,b=g.parent[i],o=6*(i-1),corner=[[a,b,1,1],[a,b,-1,-1],[b,a,-1,1],[b,a,-1,1],[a,b,-1,-1],[b,a,1,-1]];
   // The schematic striatal arbor is not connected to the reconstruction (its first node hangs off the soma only as a list parent): draw no segment across that gap.
   const gap=i===g.real;const ra=g.nodes[a].radius,rb=gap||g.nodes[b].region==='soma'?ra:g.nodes[b].radius;corner.forEach(([u,w,sgn,ac],j)=>{for(let k=0;k<3;k++){p3[3*(o+j)+k]=P[3*(gap?a:u)+k];q3[3*(o+j)+k]=P[3*(gap?a:w)+k];}sd[o+j]=sgn;uu[o+j]=ac;rd[o+j]=u===a?ra:rb;vn[o+j]=gap?a:u;});}
  const mk=d=>{const b=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,b);gl.bufferData(gl.ARRAY_BUFFER,d,gl.STATIC_DRAW);return b;};
  s.segP=mk(p3);s.segQ=mk(q3);s.segS=mk(sd);s.segU=mk(uu);s.vnode=vn;s.segR=mk(rd);s.segK=mk(new Float32Array(rd.length).fill(1));s.nodeK=mk(new Float32Array(n).fill(1));s.segV=gl.createBuffer();s.segN=segs;s.vals=new Float32Array(6*segs);s.nodeP=mk(P);s.nodeS=mk(Float32Array.from(g.nodes,a=>2*a.radius));s.nodeV=gl.createBuffer();s.nodeN=n;
  const tr=run.electro?.train,Lp=pathLength(g,P),reach=spikeReach(g,tr),dd=new Float32Array(6*segs),gg=new Float32Array(6*segs);let far=0,arb=0;for(let i=0;i<n;i++){if(i<g.real)far=Math.max(far,Lp[i]);else arb=Math.max(arb,Lp[i]);}
  // The arbor is drawn detached but is the far end of the axon, so its flash follows the cell's.
  const nd=Float32Array.from(Lp,(x,i)=>i<g.real?x:far+x);for(let j=0;j<6*segs;j++){dd[j]=nd[vn[j]];gg[j]=reach[vn[j]];}s.maxLen=far+arb;s.segD=mk(dd);s.segG=mk(gg);s.nodeD=mk(nd);s.nodeG=mk(reach);
  s.fire=tr?{train:tr,t:0,recent:[]}:null;s.cargo=cargo(g,P);s.cargoP=gl.createBuffer();s.cargoS=mk(new Float32Array(s.cargo.count).fill(2.2));s.cargoV=mk(Float32Array.from(s.cargo.dir,x=>x>0?1:.35));s.cargoS2=gl.createBuffer();s.cargoVal=new Float32Array(s.cargo.count);s.nvals=new Float32Array(n);s.frames=run.frames.length;setFrame(f=>Math.min(f,run.frames.length-1));},[run,err]);
 // Colours for the shown frame.
 useEffect(()=>{const s=S.current;if(!s.gl||!s.segN||!frames.length||s.vals.length!==6*(run.geom.n-1))return;const gl=s.gl,v=layerValues(frames[fi],nLayer,run.params),a=Math.log(range[0]),k=1/(Math.log(range[1])-a),nv=x=>x>0?Math.max(0,Math.min(1,(Math.log(x)-a)*k)):0;
  for(let i=0;i<run.geom.n;i++)s.nvals[i]=nv(v[i]);for(let j=0;j<s.vals.length;j++)s.vals[j]=s.nvals[s.vnode[j]];gl.bindBuffer(gl.ARRAY_BUFFER,s.segV);gl.bufferData(gl.ARRAY_BUFFER,s.vals,gl.DYNAMIC_DRAW);gl.bindBuffer(gl.ARRAY_BUFFER,s.nodeV);gl.bufferData(gl.ARRAY_BUFFER,s.nvals,gl.DYNAMIC_DRAW);
  // Optional structure: arbor branches and boutons are drawn thinner or thicker in proportion to the model's structural fraction x of that compartment in this frame.
  s.cargoF=run.params.cargo&&frames[fi].mv?frames[fi]:null;
  const x=frames[fi].x,on=x&&(run.params.axonLoss>0||run.params.plast>0),rd=Float32Array.from(s.vnode,i=>on?x[i]:1),ns=Float32Array.from({length:run.geom.n},(_,i)=>on?x[i]:1);
  gl.bindBuffer(gl.ARRAY_BUFFER,s.segK);gl.bufferData(gl.ARRAY_BUFFER,rd,gl.DYNAMIC_DRAW);gl.bindBuffer(gl.ARRAY_BUFFER,s.nodeK);gl.bufferData(gl.ARRAY_BUFFER,ns,gl.DYNAMIC_DRAW);},[run,fi,nLayer,range,err]);
 const dat=1-block/100,target=balanceLevel(hz,dat),nl=neuronLayers.find(l=>l[0]===nLayer),cl=cubeLayers.find(l=>l[0]===layer),t=run?.series?.[fi]?.t;
 const sel={background:'var(--surface-raised)',color:'var(--text)',border:'1px solid var(--border)',borderRadius:6,padding:'5px 8px',maxWidth:'100%'},row={display:'flex',flexWrap:'wrap',gap:10,alignItems:'center'};
 return <section className="panel"><div className="panel-heading"><div><h2>3-D viewer</h2><p>{scene==='cube'?'A 20 µm cube of striatum with 208 active dopamine release sites, computed live in your browser. Drag to rotate, scroll to zoom.':'The neuron of the current run in three dimensions, coloured by the stored frames of that run. Drag to rotate, scroll to zoom.'}</p></div>
   <div style={row} role="group" aria-label="Scene">{[['cube','Striatal cube'],['neuron','Neuron']].map(([id,label])=><Button key={id} size="sm" variant={scene===id?'primary':'secondary'} aria-pressed={scene===id} onClick={()=>setScene(id)}>{label}</Button>)}</div></div>
  <div className="inset">
   <div style={{...row,marginBottom:10}}>
    <label style={row}><span>Layer</span>{scene==='cube'?<select style={sel} value={layer} onChange={e=>setLayer(e.target.value)} aria-label="Cube layer">{cubeLayers.map(([k,l])=><option key={k} value={k}>{l}</option>)}</select>:<select style={sel} value={nLayer} onChange={e=>setNLayer(e.target.value)} aria-label="Neuron layer">{neuronLayers.map(([k,l])=><option key={k} value={k}>{l}</option>)}</select>}</label>
    <Button size="sm" variant="secondary" onClick={()=>setPlaying(v=>!v)}>{playing?'Pause':'Play'}</Button>
    {scene==='neuron'&&<><select style={sel} value={nSpeed} onChange={e=>setNSpeed(+e.target.value)} aria-label="Firing playback speed">{speeds.map(([v,l])=><option key={v} value={v}>{l}</option>)}</select>
     <label style={row}><input type="checkbox" checked={showFire} onChange={e=>setShowFire(e.target.checked)}/><span>Spike flashes</span></label><label style={row}><input type="checkbox" checked={showCargo} onChange={e=>setShowCargo(e.target.checked)}/><span>{run?.params?.cargo?'Transport dots (model cargo)':'Transport dots (illustration)'}</span></label></>}
    {scene==='cube'&&<><select style={sel} value={speed} onChange={e=>setSpeed(+e.target.value)} aria-label="Playback speed">{speeds.map(([v,l])=><option key={v} value={v}>{l}</option>)}</select>
     <Button size="sm" variant="secondary" onClick={()=>S.current.sim?.burstNow()}>Fire a burst (5 spikes at 20 Hz)</Button><Button size="sm" variant="ghost" onClick={()=>setSeed(v=>v+1)}>New site layout</Button></>}
    <Button size="sm" variant="ghost" onClick={()=>{const c=S.current.cam;if(c){c.cube={yaw:.7,pitch:.45,dist:2.6};c.neuron={yaw:0,pitch:0,dist:1};}}}>Reset view</Button>
   </div>
   {err?<div className="warning" role="alert">{err}</div>:null}
   <canvas ref={canvas} style={{width:'100%',height:'min(62vh,560px)',minHeight:300,display:err?'none':'block',borderRadius:8,border:'1px solid var(--border)',touchAction:'none',cursor:'grab'}} role="img" aria-label={scene==='cube'?`${cl[1]} in a 20 µm cube of striatum`:`${nl[1]} along the neuron`}/>
   <div style={{...row,margin:'10px 0',gap:8}}><span className="caption" style={{margin:0}}>{scene==='cube'?(layer==='da'?fmt(DA_RANGE[0])+' µM':'0'):ends(range)[0]}</span><span style={{flex:'1 1 120px',maxWidth:320,height:10,borderRadius:5,background:scene==='cube'?css:cssN}} aria-hidden="true"/><span className="caption" style={{margin:0}}>{scene==='cube'?(layer==='da'?fmt(DA_RANGE[1])+' µM (log scale; below 0.04 µM is drawn transparent)':'1 (fraction of receptors bound)'):`${ends(range)[1]} ${nl[2]} (log scale)`}</span></div>
   {scene==='cube'?<>
    <div style={{display:'grid',gridTemplateColumns:'repeat(auto-fit,minmax(min(100%,260px),1fr))',gap:'4px 24px'}}>
     <label className="control"><span>Firing rate: <strong>{fmt(hz)} Hz</strong></span><input type="range" min="0" max="20" step=".5" value={hz} onChange={e=>setHz(+e.target.value)} aria-label="Firing rate" style={{width:'100%'}}/></label>
     <label className="control"><span>DAT inhibition: <strong>{block}%</strong> (DAT at {fmt(dat)}×)</span><input type="range" min="0" max="100" step="1" value={block} onChange={e=>setBlock(+e.target.value)} aria-label="DAT inhibition" style={{width:'100%'}}/></label>
    </div>
    {stats&&<table className="data-table" style={{width:'100%'}}><tbody>
     <tr><td>Model time</td><td>{stats.t.toFixed(2)} s</td><td>Mean dopamine</td><td>{fmt(stats.mean)} µM</td></tr>
     <tr><td>Highest voxel</td><td>{fmt(stats.max)} µM</td><td>Level where release equals uptake</td><td>{dat<=0?'none (DAT fully blocked)':Number.isFinite(target)?fmt(target)+' µM':'none (release exceeds the most DAT can remove)'}</td></tr>
     <tr><td>Mean D1 occupancy</td><td>{(100*stats.d1).toFixed(1)}%</td><td>Mean D2 occupancy</td><td>{(100*stats.d2).toFixed(1)}%</td></tr>
     <tr><td>DAT uptake</td><td>{fmt(stats.uptake)} µM/s</td><td>Vesicles released so far</td><td>{stats.released}</td></tr></tbody></table>}
    <p className="caption" style={{textAlign:'left'}}>Same equations and constants as the Extracellular tissue tab: diffusion at {T.D} µm²/s, DAT with Vmax {T.vmax} µM/s and Km {T.km} µM, release probability {T.pr} per spike and site. Every site fires regularly at the chosen rate with its own phase; real neurons do not share one rate. Each release enters the voxel field {S.current.sim?fmt(1000*S.current.sim.hand*S.current.sim.dt):'4'} ms after the spike as a Gaussian, so the sharp peak right at a site in the first milliseconds is not drawn; the site flashes instead. The D1 and D2 unbinding rates (10 and 1 per second) are assumed, not measured. The sliders act on this cube only. The cube does not feed back to the neuron.</p>
    {onDat&&<div style={row}><Button size="sm" variant="secondary" disabled={busy||Math.abs((p?.dat??1)-dat)<1e-9} onClick={()=>onDat(+dat.toFixed(2))}>Rerun the neuron with DAT at {fmt(dat)}×</Button><span className="caption" style={{margin:0}}>The neuron run currently uses DAT at {fmt(p?.dat??1)}×. Its firing is set in the sidebar (pacemaker, burst or silent), not in Hz.</span></div>}
   </>:<>
    <div style={{...row,gap:12,marginBottom:6}}><span style={{minWidth:230}}>Firing now: <strong>{run?.electro?.train?(rate==null?'—':rate>0?fmt(rate)+' Hz':'no spikes'):'not available for this run'}</strong> <span className="caption" style={{margin:0}}>(last 2 s; steady mean during the challenge {fmt(run?.firing?.rate??0)} Hz)</span></span><canvas ref={raster} style={{flex:'1 1 200px',height:26,minWidth:120}} role="img" aria-label="Spikes in the last 4 seconds"/></div>
    <p className="caption" style={{textAlign:'left'}}>The flashes and the tick marks replay the spike train of the run shown here, from the membrane model ({run?.params?.firing==='burst'?'burst firing':run?.params?.firing==='silent'?'silent':'pacemaker firing'}): the first 20 s of the challenge once, then its steady pattern repeated. The clock is separate from the colour frames, so the time slider does not move it, and the recovery phase is not replayed. Each flash is stretched to about 0.1 s and takes 50 ms to spread from the soma to the farthest tip so that it can be seen; that travel time is drawn, not computed.{run?.electro?.train?.sectionRate&&run?.geom?.sec?' With the 150-compartment membrane a branch flashes more dimly in proportion to its spike rate relative to the soma (individual failed spikes are not shown).':' With this membrane model every compartment receives every spike.'} The moving dots illustrate microtubule transport, outward (bright) and inward (dim), at 30 µm/s, several times faster than fast axonal transport (a few µm/s at most) so that the movement can be seen. {run?.params?.cargo?'With the transport option on, each outward dot is as bright as the cargo in transit in the compartment it is crossing (mean of vesicle, mitochondrial and enzyme cargo, as a ratio to the unstressed cell, capped at 1) at the shown time; dot speed, number and the inward dots remain illustration, and the model has no return transport.':'With the transport option off the model has no axonal transport, so the dots show no model result.'} A dot that reaches the end of a branch restarts elsewhere on the same tree, and none crosses to the detached arbor.</p>
    <label className="control"><span>Time in the run: <strong>{Number.isFinite(t)?fmt(t)+' s':'—'}</strong> (frame {fi+1} of {frames.length})</span><input type="range" min="0" max={Math.max(0,frames.length-1)} value={fi} onChange={e=>{setPlaying(false);setFrame(+e.target.value);}} aria-label="Time in the run" style={{width:'100%'}}/></label>
    <p className="caption" style={{textAlign:'left'}}>Colours show “{nl[1]}” in each compartment of the run shown on the other tabs ({run?.geom?.cell?.name}, {run?.geom?.n} chemistry compartments; choose the neuron, including the 150-compartment Meza cell, in the sidebar). The colour scale runs from the 1st to the 99.9th percentile of the non-zero values, estimated from a sample of compartments across the whole run; values outside it take the end colours. Where a layer has the same value everywhere (for example the transport layers with the option off, all 1), the scale is instead padded around that value. Change firing, DAT, VMAT2 or NQO1 in the sidebar and the run is solved again. Widths are the model's compartment diameters (traced for the cell, assigned for the striatal arbor; never drawn thinner than 1.5 pixels), so zoom in to see the taper. The soma, dendrites and proximal axon follow the traced reconstruction, with the pixel-grid steps of the tracing smoothed for display (no point moves more than 3 µm). The striatal arbor (the detached group, with boutons as beads) is not traced: the reconstructions end in the midbrain, so its winding course is generated for display. {run?.geom?.full?'With the full-size arbor on, the model has 467,000 µm of axon in 12 branch orders, solved as one shaft and one group of boutons per order; drawn here is a single path from the trunk to a tip (1.4 mm), each bead standing for all boutons of that order, not the 4,095 branches.':"It has the model's 400 µm of axon and 7 branches, far less than a real nigral arbor."} It exchanges nothing with the cell by diffusion.{nLayer==='nqo1'?' The NQO1 layer is 0.2 × NQO1 × aminochrome ÷ (1 + aminochrome); it leaves out the NADPH and regional factors the model also applies, and NQO1 acting on the quinone itself is an optional, hypothetical route not shown here.':''}{run?.params?.axonLoss>0||run?.params?.plast>0?' With the structure option on, each arbor branch and bouton is drawn at its width times the remaining structural fraction of that compartment at the shown time (now '+fmt(100*(run.series?.[Math.min(run.series.length-1,fi)]?.x??1))+'% of intact, averaged over boutons); the on-screen minimum width shrinks in the same proportion, so a nearly lost branch fades to a broken hairline. The loss and growth rates are assumptions.':''} Damage values are model equivalents, not measured protein loss.</p>
   </>}
  </div></section>;
}
