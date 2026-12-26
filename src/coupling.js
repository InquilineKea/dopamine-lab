import {step,workspace,metrics,L} from './model.js';
import {T} from './tissue.js';

// Mean-field population mapping, not an anatomical registration: all hotspots
// share scaled copies of the reconstructed neuron's bouton pool.
export function exchangeFactory(run,base,{boutonVolume=.2,chemDt=.02}={}){
 if(!(boutonVolume>0&&Number.isFinite(boutonVolume)&&chemDt>0))throw new Error('Positive bouton volume and chemistry step required.');
 const geom=run.geom,volume=Math.round(T.rho*T.L**3)*boutonVolume,scale=volume/geom.zoneVol[1];
 const pool=run.params.vesicle==='two'?'vr':'v',reference=base.final[pool];
 if(!run.state||!(reference>0))throw new Error('Coupling requires a neuron state and a nonempty reference store.');
 return ()=>{
  const s=Object.fromEntries(Object.entries(run.state).map(([k,v])=>[k,v.slice()])),w=workspace(geom.n),p={...run.params,duration:Infinity};
  const start=metrics(geom,s,0);let pending=0,elapsed=0,h=0,ecs=s.ez[1],released=0,returned=0,datATP=0;
  const amount=key=>s[key].reduce((a,v,i)=>a+(geom.zone[i]===1?geom.up[i]*geom.volume[i]*v:0),0)*scale;
  function integrate(){
   if(!h)return;
   // The source goes through step's cytosolic solve and ATP ledger. It replaces
   // both striatal well-mixed DAT and its nonspecific clearance, not adds to them.
   const dat=pending*T.alpha/volume/h;
   step(geom,s,p,h,run.params.duration+elapsed,w,null,false,{dat,ecs});
   returned+=pending*T.alpha/T.cmol;datATP+=p.ledger?pending*T.alpha/T.cmol*L.atpPerDAT:0;
   elapsed+=h;pending=0;h=0;
  }
  return {
   ecs,
   // n sites releasing in the same step get equal quanta, set by the store before any of them.
   release(fill,n=1){
    const available=amount(pool),ratio=available/(volume*reference),want=n*T.q0*fill*ratio*T.cmol,take=Math.min(available,Math.max(0,want));
    // Release is quantal: a store that cannot supply one molecule per site releases nothing.
    if(!(take/T.cmol/n>=1))return 0;
    const f=take/available;
    for(let i=0;i<geom.n;i++)if(geom.zone[i]===1&&geom.up[i]>0){const loss=s[pool][i]*f;s.v[i]-=loss;if(pool==='vr')s.vr[i]-=loss;}
    released+=take/T.cmol;
    return take/T.alpha/n;
   },
   advance(dt,taken,concentration){pending+=taken;h+=dt;ecs=concentration;if(h>=chemDt-1e-12)integrate();},
   finish:integrate,
   report(){const end=metrics(geom,s,elapsed);return {boutonVolume,representedVolume:volume,scale,chemDt,seconds:elapsed,pool,initialFill:start[pool]/reference,
    debited:released,returned,datATP,startC:start.c,endC:end.c,startV:start[pool],endV:end[pool],damageIncrement:end.b-start.b,endDamage:end.b,
    pending:pending*T.alpha/T.cmol};}
  };
 };
}
