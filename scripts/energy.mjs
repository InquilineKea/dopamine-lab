// Ion-pumping cost of the 150-compartment nigral neuron, with the accounting of pyramidal-neuron-in-lean
// (github.com/InquilineKea/pyramidal-neuron-in-lean, neuron-sim/sim6.py): 1 ATP per 3 Na⁺ and 1 ATP per Ca²⁺ that entered.
// Usage: node scripts/energy.mjs [out=src/energy.json]
// Per mode: firing rate, ATP for Na⁺ and for Ca²⁺ (amol/s for the whole cell and µM/s of its volume). "perSpike" is the cost
// above the silent cell divided by the spikes. The silent cell is held by −0.2 µA/cm², so its cost is not a true resting cost.
import {writeFileSync} from 'node:fs';
import {simulateNigra,nigraGeometry,NIGRA_DUFOUR} from '../src/nigra.js';
import {protocol} from '../src/model.js';
const G=nigraGeometry(),SEC=30,amol=x=>x*G.volume*1e-3,r3=x=>+x.toPrecision(3);
export function energy(){
 const out={volumeUm3:Math.round(G.volume),capacitancePF:r3(G.cap),seconds:SEC,sets:{}};
 for(const [name,params] of [['default',undefined],['dufour',NIGRA_DUFOUR]]){
  const rows={};
  for(const mode of ['silent','tonic','burst']){const r=simulateNigra({duration:SEC*1000,warmup:10000,protocol:protocol(mode,0),params});
   rows[mode]={rateHz:r3(r.rate),naAmolPerS:r3(amol(r.atp)),caAmolPerS:r3(amol(r.atpCa)),naUMPerS:r3(r.atp),caUMPerS:r3(r.atpCa)};}
  for(const mode of ['tonic','burst']){const m=rows[mode],q=rows.silent;m.perSpikeAmol=r3((m.naAmolPerS+m.caAmolPerS-q.naAmolPerS-q.caAmolPerS)/m.rateHz);}
  out.sets[name]=rows;
 }
 return out;
}
// Pyramidal cells: stored runs of pyramidal-neuron-in-lean (neuron-sim/out/*_cell_firing_only.json, first epoch; one epoch is 30 s of a
// 60 Hz driven train). rest: resting Na⁺ leak cost; na, ca: cost of the epoch; spikes per 0.3 s. All amol per 30 s.
export const PYRAMIDAL={l23_mouse:{volumeUm3:2150,rest:4877,na:253275,ca:16382,spikes:18},l5_mouse:{volumeUm3:4153,rest:6952,na:299074,ca:25825,spikes:18},ca1_rat:{volumeUm3:6124,rest:7352,na:415808,ca:41403,spikes:18}};
export function pyramidal(){return Object.fromEntries(Object.entries(PYRAMIDAL).map(([k,c])=>[k,{volumeUm3:c.volumeUm3,restAmolPerS:r3(c.rest/30),restUMPerS:r3(c.rest/30/c.volumeUm3*1e3),perSpikeAmol:r3((c.na+c.ca-c.rest)/(c.spikes*100))}]));}
if(process.argv[1]&&process.argv[1].endsWith('energy.mjs')){const o={...energy(),pyramidal:pyramidal()};writeFileSync(process.argv[2]||'src/energy.json',JSON.stringify(o,null,1)+'\n');console.log(JSON.stringify(o,null,1));}
