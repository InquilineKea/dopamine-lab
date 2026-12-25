// Exploratory extensions. All kinetic constants below are assumptions unless marked measured.
// Biological topology and limitations: see redoxEvidence and README; these are not fitted neuronal kinetics.
export const R={
 ironPool:1,ironSites:5,ironKd:.1,ironPerPigment:.1, // µM, µM, µM, sites per pigment equivalent; soma only
 fenton:.001,enzyme:.01,enzymeKm:1, // µM⁻¹ s⁻¹, s⁻¹, µM; effective local chemistry, not aqueous Fenton/HRP constants
 mitoDamage:1/21600,mitoRenew:1/43200,mitoROS:.002,
 synPool:20,saturation:25,phaseTau:600,oligomerRate:1/86400,fibrilRate:1/86400,clearance:1/86400,
 nrfTau:900,defenseTau:7200,nrfHalf:.05,defenseGain:3,
 hCyto:386, // estimated effective intracellular diffusivity, µm²/s; retained from the original model
 hEcs:2500,hHalfLife:2.2 // MEASURED in vivo extracellular brain tissue: Ledo et al. 2022, NOT cytosol
};
export const redoxDefaults={extended:0,nm:1,mitoROS:1,mitophagy:1,syn:1,crowding:1,condensate:1,partition:10,nrf2:1,enzyme:0,hDiff:1};
export const redoxFields={
 mito:{label:'Functional mitochondria (proxy)',unit:'fraction',diff:0},
 pigment:{label:'New neuromelanin precursor storage',unit:'µM pigment equivalents',diff:0},
 freeFe:{label:'Unbound reactive iron (assumed pool)',unit:'µM',diff:0},
 synMon:{label:'Soluble α-synuclein',unit:'µM monomer equivalents',diff:0},
 synDrop:{label:'Condensed α-synuclein',unit:'µM monomer equivalents',diff:0},
 synOlig:{label:'DOPAL-associated α-synuclein oligomers',unit:'µM monomer equivalents',diff:0},
 synFibril:{label:'α-Synuclein fibrillar pool',unit:'µM monomer equivalents',diff:0},
 nrf:{label:'NRF2-like stress response',unit:'fraction',diff:0},
 defense:{label:'Induced antioxidant expression',unit:'fraction',diff:0}
};
export const redoxEvidence=[
 ['H₂O₂ transport','Extracellular D* = 2,500 µm²/s; half-life 2.2 s (in vivo tissue). Intracellular D = 386 µm²/s remains an estimate. No shared clearance or membrane permeability is inferred.','Ledo et al. (2022)','https://doi.org/10.1016/j.redox.2022.102250'],
 ['Mitochondrial peroxide gradients','Experiments support gradients near mitochondria and strong PRX buffering; our local ROS source, health fraction, ATP coupling and repair rates are illustrative. No resolved cristae, ETC or organelle membranes.','Hoehne et al. (2022)','https://doi.org/10.15252/embj.2021109169'],
 ['Neuromelanin and iron','Finite somatic iron-binding capacity plus retention of the aminochrome sequestration flux. Binding constants and pigment conversion are assumed; this is not pigment maturation, iron-valence cycling or inflammatory release. Rodent geometry is not evidence for human neuromelanin abundance.','Zucca et al. (2021)','https://pmc.ncbi.nlm.nih.gov/articles/PMC7829956/'],
 ['Iron-mediated oxidation','Effective local peroxide consumption and protein-damage yield. The familiar aqueous Fenton constant depends strongly on ligands and pH; no measured cellular constant is claimed. Hydroxyl radicals are not diffused across the neuron.','Park et al. (2005)','https://doi.org/10.1073/pnas.0502051102'],
 ['Enzymatic dopamine oxidation','Optional peroxidase-like DA + H₂O₂ → quinone flux, off by default. Experiments with purified tyrosinase/HRP motivate a pathway, not an endogenous neuronal enzyme concentration or rate.','Purified HRP study (1999)','https://doi.org/10.1515/bc.1999.085'],
 ['α-Synuclein and DOPAL','DOPAL promotes soluble oligomers that can inhibit fibrils. Here oligomers and fibrils are separate branches; no mandatory oligomer → fibril conversion. Amounts and rates are assumed, and α-synuclein is a signaling/toxicity proxy rather than an additional adduct stoichiometry.','Follmer et al. (2015)','https://www.jbc.org/article/S0021-9258(20)43977-8/fulltext'],
 ['Condensate microchemistry','In vitro α-synuclein phase separation depends on concentration/crowding and can precede solidification. A two-phase equilibrium partition approximation changes local quinone competition; partition coefficients and volume fraction are hypothetical. No phase-field geometry or claim that all droplets are toxic.','Ray et al. (2020)','https://doi.org/10.1038/s41557-020-0465-9'],
 ['Hormesis / adaptive defenses','Delayed stress sensing → antioxidant expression and mitophagy. Network topology is informed by ROS/KEAP1–NRF2 modeling; our delays, gains and thresholds are not fits or a port of that model. A beneficial response is not guaranteed and does not justify deliberate exposure.','Kolodkin et al. (2020)','https://doi.org/10.1038/s41540-020-00150-w']
];
// Exact equilibrium of one finite binding-site pool: Fe + site ↔ bound. Stable quadratic root.
export function freeIron(total,sites,kd=R.ironKd){
 const b=sites+kd-total,root=Math.sqrt(b*b+4*total*kd);
 return b>=0?2*total*kd/(root+b||1):(root-b)/2;
}
// Both concentrations are whole-volume averages. K = condensed/dilute concentration.
export function partitionFactor(phi,k1,k2){return (1-phi+phi*k1*k2)/((1-phi+phi*k1)*(1-phi+phi*k2));}
export function phaseFactors(condensed,p){
 const phi=p.condensate?Math.min(.2,condensed/1000):0;
 return {phi,gsh:partitionFactor(phi,p.partition,.2),protein:partitionFactor(phi,p.partition,5)};
}
// Forward bounded extent for the lumped peroxidase reaction; consumes one DA and one H₂O₂ per quinone.
export function enzymeExtent(c,h,activity,dt){return Math.min(c,h)*(-Math.expm1(-dt*R.enzyme*activity*Math.max(c,h)/(R.enzymeKm+c)));}
export function initRedox(s,p,geom){
 s.mito.fill(1);s.synMon.fill(R.synPool*p.syn);
 for(let i=0;i<geom.n;i++)s.freeFe[i]=freeIron(R.ironPool*p.iron,geom.nodes[i].region==='soma'?R.ironSites*p.nm:0);
}
const move=(s,from,to,i,k,dt)=>{const x=s[from][i]*(-Math.expm1(-k*dt));s[from][i]-=x;s[to][i]+=x;};
// Local, non-diffusing slow states. Alpha-synuclein turnover includes immediate monomer replacement
// at fixed total pool; it is not literal refolding of oligomers/fibrils. All transfers conserve monomer equivalents.
export function slowStep(s,i,p,dt){
 const h=s.h[i],l=s.l[i],o=s.synOlig[i],f=s.synFibril[i];
 const inj=R.mitoDamage*(h/(.1+h)+l/(1+l)+o/20+f/40);
 const renew=R.mitoRenew*p.mitophagy*(1+s.defense[i]);
 s.mito[i]=(s.mito[i]+dt*renew)/(1+dt*(renew+inj));
 const target=p.nrf2>0?h/(R.nrfHalf+h):0;
 s.nrf[i]=target+(s.nrf[i]-target)*Math.exp(-dt/R.nrfTau);
 s.defense[i]=s.nrf[i]+(s.defense[i]-s.nrf[i])*Math.exp(-dt/R.defenseTau);
 const sat=p.condensate?R.saturation/p.crowding:Infinity;
 const amount=(s.synMon[i]-sat)*(-Math.expm1(-dt/R.phaseTau));
 if(amount>0){const x=Math.min(s.synMon[i],amount);s.synMon[i]-=x;s.synDrop[i]+=x;}
 else{const x=Math.min(s.synDrop[i],-amount);s.synDrop[i]-=x;s.synMon[i]+=x;}
 const olig=R.oligomerRate*l/(.1+l),solid=R.fibrilRate/(1+s.c[i]/10+l/.1);
 move(s,'synMon','synOlig',i,olig,dt);move(s,'synDrop','synOlig',i,olig,dt);
 move(s,'synDrop','synFibril',i,solid,dt);
 const clear=R.clearance*p.repair*s.atp[i];
 move(s,'synOlig','synMon',i,clear,dt);move(s,'synFibril','synMon',i,.2*clear,dt);
}
export function peroxideKernel(r,t,D=R.hEcs,k=Math.log(2)/R.hHalfLife){
 if(!(t>0))return 0;
 return Math.exp(-r*r/(4*D*t)-k*t)/Math.pow(4*Math.PI*D*t,1.5);
}
// Coarse, illustrative regional topology for long runs; NOT a decimation of any measured reconstruction.
export function slowGeometry(){
 const nodes=[
  {region:'soma',zone:0,density:.3,volume:1000,parent:-1},
  {region:'dendrite',zone:0,density:.15,volume:5000,parent:0},
  {region:'bouton',zone:1,density:1,volume:1,parent:0}
 ];
 const volume=Float64Array.from(nodes.map(n=>n.volume)),up=new Float64Array([.3,.15,1]);
 return {n:3,nodes,volume,parent:new Int32Array([-1,0,0]),conduct:new Float64Array([0,.01,0]),zone:new Int8Array([0,0,1]),up,rel:new Float64Array([.03,.015,1]),zoneVol:[1050,1],totalVolume:6001,cell:{name:'reduced-soma-dendrite-bouton'},dx:0};
}
