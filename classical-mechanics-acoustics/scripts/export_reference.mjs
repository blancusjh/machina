// One-time extraction of reference geometry, never used by the native runtime.
import fs from 'node:fs';
import vm from 'node:vm';
const source = fs.readFileSync(process.argv[2], 'utf8');
const code = source.slice(source.indexOf('"use strict";'), source.indexOf('const CLOCK ='));
const sandbox = { console, output:null };
vm.createContext(sandbox);
vm.runInContext(code + `
const mechanism = buildMechanism(ANTIKYTHERA, {friction:0});
if (mechanism.errors.length) throw Error(JSON.stringify(mechanism.errors));
output = {
 arbors: [...mechanism.arbors.values()].map(a=>({name:a.name,body:a.body.index,
   inertia:a.body.I,mass:a.mass,local:a.local,centre:mechanism.axisPos(a),
   carrier:a.carrier?a.carrier.body.index:null})),
 gears: [...mechanism.gears.values()].map(g=>({name:g.name,body:g.arbor.body.index,
   teeth:g.N,module:g.module,thickness:g.thick,layer:g.layer,spokes:g.spokes,
   phase:g.phase,centre:mechanism.axisPos(g.arbor)})),
 meshes: mechanism.world.constraints.filter(c=>c.type==='mesh').map(c=>({
   first:c.a.index,second:c.b.index,carrier:c.ref?c.ref.index:null,ra:c.ra,rb:c.rb})),
 pinslots: mechanism.world.constraints.filter(c=>c.type==='pinslot').map(c=>({
   pin:c.pin.index,slot:c.slot.index,carrier:c.ref?c.ref.index:null,
   radius:c.e/1000,offset:c.e*c.ratio/1000,orientation:c.psi})),
 dials: [...mechanism.dials.values()].map(d=>({name:d.name,body:d.arbor.body.index,sign:d.sign})),
 drive:mechanism.drive.body.index,forward:mechanism.forward,
 mean_rates:Array.from(mechanism.meanKin), warnings:mechanism.warnings,
 specification:ANTIKYTHERA
};`, sandbox);
fs.writeFileSync(process.argv[3], JSON.stringify(sandbox.output,null,2)+'\n');
vm.runInContext(source.slice(source.indexOf('const ZODIAC ='), source.indexOf('/* ===================================================================\n   Languages:')) + `
output.plates={zodiac:ZODIAC,egypt:EGYPT,months:MONTHS,games:GAMES,numbers:GREEK_NUM,exeligmos:EXELIGMOS,top:PARAPEGMA_TOP,bottom:PARAPEGMA_BOTTOM};`,sandbox);
fs.writeFileSync(process.argv[3], JSON.stringify(sandbox.output,null,2)+'\n');
