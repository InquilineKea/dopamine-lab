import {simulate,defaults,buffers} from './model.js';
let referenceCache=new Map();
const reference=(p)=>{const key=`${p.duration}:${p.recovery}:${p.oxidation}:${p.adduction}:${p.diffusion}`;if(!referenceCache.has(key))referenceCache.set(key,simulate({duration:p.duration,recovery:p.recovery,oxidation:p.oxidation,adduction:p.adduction,diffusion:p.diffusion}));return referenceCache.get(key);};
onmessage=({data:{id,type,params,mode}})=>{
 try{
  const p={...defaults,...params};
  if(type==='run'){
   postMessage({id,type:'progress',text:'Solving reference reaction–diffusion system…'});const base=reference(p);
   postMessage({id,type:'progress',text:'Solving your experiment…'});const run=simulate(p);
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
