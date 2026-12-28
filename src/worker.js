import {exchangeFactory} from './coupling.js';
import {liveCase} from './p187s.js';
import {experiment,datSweep,fromNeuron} from './tissue.js';
import {simulateSlow,simulate,defaults,buffers,spikeWindow as window4,train,dendScale} from './model.js';
const spikeWindow=(p,v,e)=>{const w=window4(p,v,e),t=train(p.firing,p.drive,p.membrane,dendScale(null,null,p));const plain=t=>({onset:Array.from(t.onset),spikes:Array.from(t.spikes),start:t.start,period:t.period,sectionRate:t.profile?.rate?Array.from(t.profile.rate):null});w.train=plain(t);w.rest=plain(train('tonic',0,p.membrane,dendScale(null,null,p)));return w;};
let referenceCache=new Map();
const referenceParams=(p)=>({duration:p.duration,recovery:p.recovery,oxidation:p.oxidation,adduction:p.adduction,diffusion:p.diffusion,neuron:p.neuron,membrane:p.membrane,vesicle:p.vesicle,ledger:p.ledger,rundown:p.rundown,calibrated:p.calibrated,oxBound:p.oxBound,extended:p.extended,hDiff:p.hDiff,arbor:p.arbor,axonCost:p.axonCost});
const reference=(p)=>{const key=JSON.stringify(referenceParams(p));if(!referenceCache.has(key)){const run=simulate(referenceParams(p));run.electro=spikeWindow(run.params,run.series[0].v,run.series[0].e);if(referenceCache.size>=6)referenceCache.delete(referenceCache.keys().next().value);referenceCache.set(key,run);}return referenceCache.get(key);};
onmessage=({data:{id,type,params,mode,slow,tissue}})=>{
 try{
  if(type==='tissue'){const rows=[],{link,twoWay,boutonVolume,...cfg}=tissue,np={...defaults,...params,recovery:0};datSweep.forEach((dat,j)=>{
    let neuron=null,run=cfg,exchange;
    if(link){postMessage({id,type:'progress',text:`Neuron run at DAT ${dat}× (sweep ${j+1} / ${datSweep.length})`});const state=simulate({...np,dat:np.dat*dat},{frames:false,state:!!twoWay}),base=reference(np);neuron=fromNeuron(state,base);if(twoWay)exchange=exchangeFactory(state,base,{boutonVolume});run={...cfg,fill:cfg.fill*(twoWay?1:neuron.fill),rel:neuron.rel*neuron.structure,tonicHz:neuron.tonicHz};}
    // Optional arbor structure: the surviving bouton fraction at the end of the challenge scales the cube's release probability and DAT capacity.
    const row=experiment({...run,dat:link?np.dat*dat*neuron.structure:dat},(i,n)=>postMessage({id,type:'progress',text:`3-D tissue: DAT ${dat}× · trial ${i} / ${n} (sweep ${j+1} / ${datSweep.length})`}),{exchangeFactory:exchange});
    rows.push({...row,sweep:dat,neuron,perDamage:neuron?row.S/neuron.damageRatio:NaN});});
   postMessage({id,type:'tissueResult',rows,input:JSON.stringify(link?{tissue,params:{...defaults,...params}}:{tissue})});return;}
  if(type==='p187s'){const t0=performance.now(),result=liveCase(params,simulate,text=>postMessage({id,type:'progress',text}));postMessage({id,type:'p187sResult',result:{...result,seconds:(performance.now()-t0)/1000}});return;}
  const p={...defaults,...params};
  if(type==='slow'){
   postMessage({id,type:'progress',text:slow?.hours>72?'Solving '+slow.hours/168+' weeks and the NRF2-off control; this can take a minute, or several with the full-size arbor…':'Solving reduced hours-to-days model and NRF2-off control…'});
   const run=simulateSlow(p,slow),control=simulateSlow({...p,nrf2:0},slow);
   postMessage({id,type:'slowResult',run,control,input:JSON.stringify(p)});
  }else if(type==='run'){
   postMessage({id,type:'progress',text:'Integrating membrane models and the reference reaction–diffusion system…'});const base=reference(p);
   postMessage({id,type:'progress',text:'Solving your experiment…'});const run=simulate(p);run.electro=spikeWindow(p,run.series[0].v,run.series[0].e);
   postMessage({id,type:'result',run,base});
  }else if(type==='buffers'){
   const current=simulate(p,{frames:false}),results=[];
   for(let i=0;i<buffers.length;i++){
    const [key,label]=buffers[i];postMessage({id,type:'progress',text:`Counterfactual ${i+1} / ${buffers.length}: ${label}`});
    const value=mode==='double'?Math.min(4,p[key]*2):mode==='restore'?1:0;
    const result=simulate({...p,[key]:value},{frames:false});
    results.push({key,label,value,current:p[key],damage:result.final.b,delta:100*(result.final.b/current.final.b-1)});
   }
   postMessage({id,type:'buffersResult',results,mode});
  }else if(type==='uncertainty'){
   const results=[];
   for(const ox of [.3,3])for(const ad of [.3,3]){
    postMessage({id,type:'progress',text:`Assumption sensitivity ${results.length+1} / 4…`});
    const pp={...p,oxidation:ox,adduction:ad};const run=simulate(pp,{frames:false}),base=reference(pp);
    results.push({ox,ad,damage:run.final.b,ratio:run.final.b/base.final.b});
   }
   postMessage({id,type:'uncertaintyResult',results});
  }
 }catch(e){postMessage({id,type:'error',message:e.message});}
};
