// Stated conclusions as named checks. Each claim computes one number from the stored P187S sweeps, the full check runs or the
// calibration fit and compares it with a limit, so regenerating the data or changing an assumed rate lists by name which
// conclusions no longer hold. Limits restate what the text says; they are not measurements.
import {pick,combos,rescaleYields,yieldRanges,ranges,OX_BOUND} from './p187s.js';
const R='all';
// Stored tree runs with assumed rates changed by rescaling (see rescaleYields): m = DOPAL-to-protein rate, yq and yh = quinone and
// peroxide damage yields, ox = oxidation multiple (calibrated dataset only). All 1 returns the stored values.
export const BASE={m:1,yq:1,yh:1,ox:1};
export const isBase=w=>Object.keys(BASE).every(k=>(w[k]??1)===1);
const view=(data,w)=>{const cal=!!data.calibrated,o={...BASE,...w,ox:cal?(w.ox??1):1},base=isBase(o),f=data.fractions[0];
 const at=(combo,q,fr,region=R)=>{const r=pick(data,{combo,q,f:fr});return base?r.final[region]:rescaleYields(r,o,cal,region);};
 const ratios=(q,key='b',region=R)=>combos.map(c=>at(c,q,f,region)[key]/at(c,q,1,region)[key]);
 return {data,cal,f,at,ratios,all:(key='b',region=R)=>data.nqoQ.flatMap(q=>ratios(q,key,region)),tree:data.runs.filter(r=>!r.slow)};};
const max=x=>Math.max(...x),min=x=>Math.min(...x),span=x=>[min(x),max(x)],dev=x=>max(x.map(v=>Math.abs(v-1)));
const err=(data,runs,ox=1)=>max(runs.map(r=>Math.abs(rescaleYields(pick(data,{combo:r.combo,q:r.q,f:r.f}),{m:r.m,yq:r.yq,yh:r.yh,ox},!!data.calibrated).b/r.final.all.b-1)));
// op: '<' value must stay below the limit, '>' above it, 'in' inside [lo, hi]. A value [lowest, highest] must satisfy it at both ends.
// "No effect" claims measure the largest distance from ×1 in either direction. fixed: describes stored runs, so "what if" does not apply.
export const CLAIMS=[
 {id:'calibrated-mutant-invisible',text:'With calibrated rates, 2% working NQO1 changes whole-neuron total damage by under 0.5% for every stressor combination and NQO1-on-quinone rate.',op:'<',limit:.005,value:({cal})=>dev(cal.all())},
 {id:'calibrated-mutant-invisible-boutons',text:'The same holds in boutons.',op:'<',limit:.005,value:({cal})=>dev(cal.all('b','bouton'))},
 {id:'calibrated-dopal-dominates',text:'With calibrated rates, DOPAL adducts are over 99% of total damage in every run.',op:'>',limit:.99,value:({cal})=>min(cal.tree.map(r=>{const v=cal.at(r.combo,r.q,r.f);return v.bl/v.b;}))},
 {id:'calibrated-quinone-negligible',text:'With calibrated rates, quinone adducts are under 0.01% of total damage in every run.',op:'<',limit:1e-4,value:({cal})=>max(cal.tree.map(r=>{const v=cal.at(r.combo,r.q,r.f);return v.bq/v.b;}))},
 {id:'default-mutant-visible',text:'With default rates, 2% working NQO1 raises whole-neuron total damage at NQO1-on-quinone rate 1×: the largest ratio over the stressor combinations is about ×1.6.',op:'in',limit:[1.5,1.7],value:({def})=>max(def.ratios(1))},
 {id:'default-needs-nqo1-rate',text:'With default rates the mutant changes whole-neuron total damage by under 0.5% when NQO1 does not act on dopamine-o-quinone (rate 0).',op:'<',limit:.005,value:({def})=>dev(def.ratios(0))},
 {id:'quinone-routing-shift-calibrated',text:'With calibrated rates the mutant still raises quinone adducts ×1.7 to ×2.2 at NQO1-on-quinone rate 1× for every stressor combination.',op:'in',limit:[1.7,2.2],value:({cal})=>span(cal.ratios(1,'bq'))},
 {id:'quinone-routing-shift-default',text:'With default rates the mutant raises quinone adducts ×1.5 to ×2.0 at NQO1-on-quinone rate 1× for every stressor combination.',op:'in',limit:[1.5,2.0],value:({def})=>span(def.ratios(1,'bq'))},
 {id:'no-thiol-tipping-point',fixed:1,text:'Mean bouton GSH stays within 0.5% of its starting level at every recorded time in both sweeps (the sampled mean only; this is what the tab means by no tipping point).',op:'<',limit:.005,value:({cal,def})=>max([cal,def].flatMap(s=>s.tree.flatMap(r=>r.series.map(m=>Math.abs(1-m.g/r.series[0].g)))))},
 {id:'three-volume-model-agrees',fixed:1,text:'The three-volume hours-to-days model also shows a calibrated mutant change in total damage under 0.5%.',op:'<',limit:.005,value:({cal})=>dev(cal.data.runs.filter(r=>r.slow&&r.f===cal.f).map(r=>r.final.b/pick(cal.data,{combo:r.combo,q:r.q,f:1,slow:true}).final.b))},
 {id:'dopal-rate-does-not-decide',fixed:1,text:'With calibrated rates the mutant changes whole-neuron total damage by under 0.5% at each of the six DOPAL-to-protein rates tried, from 0 to 4× the model value.',op:'<',limit:.005,value:({cal})=>dev(ranges(cal.data).flatMap(r=>r.ratio.flatMap(x=>[x.min,x.max])))},
 {id:'yields-alone-do-not-reveal-mutant',fixed:1,text:'With calibrated rates and the model DOPAL rate, no quinone or peroxide damage yield in the grid moves the mutant more than 0.05% from wild type.',op:'<',limit:.0005,value:({cal})=>dev(yieldRanges(cal.data,1).flatMap(r=>r.cells.flatMap(c=>[c.min,c.max])))},
 {id:'two-routes-small-reveal-mutant',fixed:1,text:'With calibrated rates the mutant can exceed ×1.1 (largest case over stressor combinations and NQO1-on-quinone rates) once DOPAL adducts are off and the peroxide yield is 0.01×, at the unchanged quinone yield.',op:'>',limit:1.1,value:({cal})=>yieldRanges(cal.data,0).find(r=>r.yh===.01).cells.find(c=>c.yq===1).max},
 {id:'neuromelanin-rate-mutant-small',fixed:1,text:'At the neuromelanin-implied oxidation rate and the model DOPAL rate, the mutant changes whole-neuron total damage by under 1% across the yield grid.',op:'<',limit:.01,value:({cal})=>dev(yieldRanges(cal.data,1,R,OX_BOUND).flatMap(r=>r.cells.flatMap(c=>[c.min,c.max])))},
 {id:'calibrated-atp-dip',fixed:1,text:'Every calibrated run ends with whole-neuron ATP availability between 0.88 and 0.92 (model scale on which the default runs end at 0.95 to 0.96; not a fraction of the resting level).',op:'in',limit:[.88,.92],value:({cal})=>span(cal.tree.map(r=>r.final.all.atp))},
 {id:'default-atp-holds',fixed:1,text:'Every default run ends with whole-neuron ATP availability between 0.95 and 0.96.',op:'in',limit:[.95,.96],value:({def})=>span(def.tree.map(r=>r.final.all.atp))},
 {id:'atp-dip-follows-mitochondria',fixed:1,text:'That dip comes with whole-neuron mitochondrial integrity below 0.7 in every calibrated run.',op:'<',limit:.7,value:({cal})=>max(cal.tree.map(r=>r.final.all.mito))},
 {id:'default-mitochondria-intact',fixed:1,text:'Every default run keeps whole-neuron mitochondrial integrity above 0.95.',op:'>',limit:.95,value:({def})=>min(def.tree.map(r=>r.final.all.mito))},
 {id:'atp-independent-of-damage-yields',fixed:1,text:'ATP in the calibrated full runs of the damage-yield check stays within 0.005 of the stored runs at every DOPAL rate and yield those runs used.',op:'<',limit:.005,value:({cal,checks})=>max(checks.yields.runs.filter(r=>r.cal).map(r=>Math.abs(r.final.all.atp-pick(cal.data,{combo:r.combo,q:r.q,f:r.f}).final.all.atp)))},
 {id:'rescaling-accurate-calibrated',fixed:1,text:'Rescaled calibrated total damage is within 2% of the full runs (whole neuron).',op:'<',limit:.02,value:({cal,checks})=>err(cal.data,checks.yields.runs.filter(r=>r.cal))},
 {id:'rescaling-accurate-default',fixed:1,text:'Rescaled default total damage is within 15% of the full runs (whole neuron).',op:'<',limit:.15,value:({def,checks})=>err(def.data,checks.yields.runs.filter(r=>!r.cal))},
 {id:'rescaling-accurate-neuromelanin',fixed:1,text:'Rescaled total damage at the neuromelanin-implied rate is within 1% of the full runs (whole neuron).',op:'<',limit:.01,value:({cal,checks})=>err(cal.data,checks.nm.runs,OX_BOUND)},
 {id:'buffer-oxidation-too-slow-for-pigment',fixed:1,text:'Building neuromelanin at the lowest measured rate needs more than 10 times the calibrated oxidation flux.',op:'>',limit:10,value:({calibration})=>calibration.nmFlux[0]/calibration.after.oxFlux},
 {id:'neuromelanin-rate-below-default',fixed:1,text:'The neuromelanin-implied oxidation rate is still below the default (uncalibrated) rate.',op:'<',limit:1,value:({calibration})=>calibration.fit.ox*calibration.nmFlux[1]/calibration.after.oxFlux},
];
const holds=(c,v)=>[v].flat().every(v=>Number.isFinite(v)&&(c.op==='<'?v<c.limit:c.op==='>'?v>c.limit:v>=c.limit[0]&&v<=c.limit[1]));
// sets: {def, cal} sweep data; checks: {yields, nm} full check runs; calibration: the fit; whatIf: see BASE.
export function evaluate({def,cal,checks,calibration},whatIf=BASE){
 const base=isBase(whatIf),ctx={def:view(def,whatIf),cal:view(cal,whatIf),checks,calibration},stored={...ctx,def:view(def,BASE),cal:view(cal,BASE)};
 return CLAIMS.map(c=>{const skip=!base&&!!c.fixed,value=c.value(skip?stored:ctx);return {id:c.id,text:c.text,op:c.op,limit:c.limit,fixed:!!c.fixed,value,ok:holds(c,value)};});
}
