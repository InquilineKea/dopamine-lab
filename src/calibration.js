import {cal,quinoneRates,quinoneSinks} from './model.js';
// Calibration targets and the model quantities compared with them. Fitting is done offline by scripts/calibrate.mjs.
// Every mapping from a tissue, culture or buffer measurement to a model field is an assumption and is stated in `map`.
export const NM={ugPerMg:[.3,3.7],years:[15,70],mw:150};
// Autoxidation without added iron: 20 µM dopamine gives 0.24 µM H₂O₂ per hour at pH 7.4 (Sun et al. 2018), one H₂O₂ per dopamine oxidized.
export const kAutox=.24/20/3600;
export const targets=[
 {id:'cSoma',label:'Cytosolic dopamine, soma',unit:'µM',value:.1,bound:'upper',use:'fit',fits:'VMAT2 uptake',source:'Mosharov et al. 2009, Neuron 62:218',url:'https://pmc.ncbi.nlm.nih.gov/articles/PMC2677560/',prep:'Cultured mouse ventral midbrain neurons, intracellular patch electrochemistry',map:'Untreated neurons were below the 0.1 µM detection limit. The fit puts the soma at that limit, so 0.1 µM is an upper bound, not a measured value.'},
 {id:'store',label:'Vesicular store, boutons',unit:'µM equivalent',value:null,use:'fit',fits:'MAO rate',source:'Model reference state (Best et al. 2009 anchor)',prep:'Not a measurement',map:'Constraint, not data: the store is held at its reference size so that the fit moves dopamine out of the cytosol without inflating the store. Cytosolic dopamine alone cannot separate VMAT2 from MAO.'},
 {id:'dopal',label:'DOPAL / dopamine, boutons',unit:'%',value:3,use:'fit',fits:'ALDH clearance',source:'Goldstein et al. 2011, Eur J Neurol 18:703',url:'https://pmc.ncbi.nlm.nih.gov/articles/PMC4580229/',prep:'Human control putamen, post mortem',map:'Tissue DOPAL over tissue dopamine is compared with bouton DOPAL over bouton cytosolic plus vesicular dopamine. Post-mortem delay and non-neuronal tissue are ignored.'},
 {id:'kox',label:'Dopamine autoxidation constant',unit:'10⁻⁶ s⁻¹',value:kAutox*1e6,use:'set',fits:'Oxidation rate',source:'Sun et al. 2018, Front Neurosci 12:859',url:'https://pmc.ncbi.nlm.nih.gov/articles/PMC6275323/',prep:'Buffer, pH 7.4, 22 °C, no added iron',map:'Set directly, not fitted: H₂O₂ formed per hour divided by dopamine present, one H₂O₂ per dopamine oxidized. Cytosol is warmer and contains iron and enzymes, so this is a lower bound.'},
 {id:'turnover',label:'Dopamine turnover through MAO, boutons',unit:'µM/h',value:null,range:null,use:'check',source:'Dedek et al. 1979, J Neurochem 33:687',url:'https://onlinelibrary.wiley.com/doi/10.1111/j.1471-4159.1979.tb05213.x',prep:'Rat striatum, 16 to 46 nmol per g tissue per hour; the range also uses Nissbrandt & Carlsson 1987, J Neurochem 49:959',map:'Not converted: nmol per gram of tissue cannot be turned into µM in the terminal without the terminal volume fraction. Shown so the model flux is visible; at steady state it equals synthesis whatever the MAO rate.'},
 {id:'cysLife',label:'Residence time of cysteinyl-dopamine implied by 0.1 to 1% of dopamine',unit:'h',value:null,use:'check',source:'Fornstedt et al. 1986, Neuropharmacology 25:451',url:'https://europepmc.org/article/MED/3086766',prep:'Brain tissue of eight mammalian species',map:'The model has no cysteinyl-dopamine pool. Residence time = (0.1 to 1% of bouton dopamine) / (model flux of quinone to cysteine and GSH). No measurement of this residence time was found, so it is a consistency figure only.'},
 {id:'nmOx',label:'Oxidation flux needed to build neuromelanin, soma',unit:'10⁻⁶ µM/s',value:null,use:'check',source:'Zecca et al. 2002, FEBS Lett 510:216',url:'https://febs.onlinelibrary.wiley.com/doi/10.1016/S0014-5793(01)03269-0',prep:'Human substantia nigra, 0.3–0.8 µg/mg at 10–20 years to 2.3–3.7 µg/mg at 50–90 years',map:'Rough conversion (assumption): pigment gain per mg tissue over the years between the age bands, at 150 g/mol per dopamine-derived unit and 1 mg tissue per µL. Averaged over tissue, so the flux inside pigmented neurons is higher. Every oxidized dopamine would have to end as pigment.'}
];
export const nmFlux=()=>{const [a,b]=NM.ugPerMg,[y0,y1]=NM.years;return [(2.3-.8),(b-a)].map(d=>d/NM.mw*1e6/((y1-y0)*365.25*86400));};
// Model quantities from a finished run that kept its state (simulate(...,{state:true})).
export function observe(run){
 const {geom,state:s,params:p}=run,vol=r=>{let v=0;for(let i=0;i<geom.n;i++)if(geom.nodes[i].region===r)v+=geom.volume[i];return v;};
 const mean=(k,r)=>{let a=0;for(let i=0;i<geom.n;i++)if(geom.nodes[i].region===r)a+=s[k][i]*geom.volume[i];return a/vol(r);};
 const da=mean('c','bouton')+mean('v','bouton');
 // Regional fluxes from the final state, not whole-cell averages: oxidation in the soma (compared with somatic pigment) and quinone capture by cysteine and GSH in boutons (compared with bouton dopamine).
 const kq=quinoneRates(p.ph),flux=(r,f)=>{let a=0;for(let i=0;i<geom.n;i++)if(geom.nodes[i].region===r)a+=f(i)*geom.volume[i];return a/vol(r);};
 const ox=flux('soma',i=>.001*cal(p).ox*p.oxidation*(p.extended?s.freeFe[i]:p.iron)*s.c[i]),conj=flux('bouton',i=>{const k=quinoneSinks(p,s.g[i],kq);return (k.qg+k.qy)*s.q[i];});
 return {cSoma:mean('c','soma'),cBouton:mean('c','bouton'),store:mean('v','bouton'),dopalUM:mean('l','bouton'),dopal:100*mean('l','bouton')/da,
  turnover:run.flux.cycle.mao*3600,oxFlux:ox,conjFlux:conj,cysLife:[.001,.01].map(f=>f*da/conj/3600),
  damage:{bq:mean('bq','bouton'),bl:mean('bl','bouton'),bh:mean('bh','bouton'),b:mean('b','bouton')}};
}
