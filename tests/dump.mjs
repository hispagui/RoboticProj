// Evaluate the JS port on fixed inputs and print JSON for the Python cross-check.
import * as so3 from '../docs/js/so3.js';
import * as se3 from '../docs/js/se3.js';
import * as hom from '../docs/js/homotopy.js';
import { Manipulator } from '../docs/js/kinematics.js';
import { PRESETS } from '../docs/js/robots.js';
import fs from 'fs';
const inp = JSON.parse(fs.readFileSync(process.argv[2]));
const arm = new Manipulator(PRESETS.didactic6);
const out = {
  so3exp: inp.w.map(so3.exp), so3log: inp.w.map(w => so3.log(so3.exp(w))),
  se3exp: inp.xi.map(se3.exp), se3log: inp.xi.map(x => se3.log(se3.exp(x))),
  adj: inp.xi.map(x => se3.adjoint(se3.exp(x))),
  fk: inp.th.map(t => arm.fk(t)), Js: inp.th.map(t => arm.spaceJacobian(t)), Jb: inp.th.map(t => arm.bodyJacobian(t)),
  screw: inp.xi.slice(0,4).map((x,i)=> se3.screwInterpolate(se3.exp(x), se3.exp(inp.xi[i+4]), 0.37)),
  dec: inp.xi.slice(0,4).map((x,i)=> se3.decoupledInterpolate(se3.exp(x), se3.exp(inp.xi[i+4]), 0.37)),
  word: hom.reducedWord(inp.path, inp.obs), wind: hom.windingSignature(inp.path, inp.obs),
  jacErr: arm.validate(50),
  ik: inp.th.slice(0,5).map(t => { const Td = arm.fk(t); let r; for (let k=0;k<8;k++){ r = arm.numericalIK(Td); if (r.ok) break; } return se3.geodesicDistance(arm.fk(r.theta), Td); }),
  pi: so3.log(so3.exp([0, Math.PI*0.999999999, 0])),
};
console.log(JSON.stringify(out));
