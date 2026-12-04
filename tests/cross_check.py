import os, json, subprocess, sys 
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from maths import so3, se3, homotopy
import importlib.util
spec = importlib.util.spec_from_file_location('kin', os.path.join(os.path.dirname(__file__), '..', 'kinematics.py')); kin = importlib.util.module_from_spec(spec); spec.loader.exec_module(kin)
rng = np.random.default_rng(1)
w = (rng.normal(size=(20,3))*1.5).tolist() + [[0,0,1e-12],[0,3.14159,0]]
xi = (rng.normal(size=(20,6))).tolist()
th = rng.uniform(-np.pi, np.pi, (20,6)).tolist()
t = np.linspace(0, 4*np.pi, 200); path = np.c_[np.cos(t)*(1+t/10), np.sin(t)*(1+t/10)].tolist()
obs = [[0.1,0.2],[2.0,-0.5],[-1.5,0.0]]
json.dump(dict(w=w, xi=xi, th=th, path=path, obs=obs), open('in.json','w'))
js = json.loads(subprocess.check_output(['node', os.path.join(os.path.dirname(__file__), 'dump.mjs'), 'in.json']))
L1,L2,L3,L4 = .4,.4,.2,.1
joints = [([0,0,1],[0,0,0]),([0,1,0],[0,0,L1]),([0,1,0],[0,0,L1+L2]),([0,0,1],[0,0,L1+L2+L3]),([0,1,0],[0,0,L1+L2+L3]),([0,0,1],[0,0,L1+L2+L3])]
arm = kin.Manipulator.from_revolute(joints, se3.make(np.eye(3), [0,0,L1+L2+L3+L4]))
def err(a, b): return float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))))
res = {
 'so3.exp': err(js['so3exp'], [so3.exp(x) for x in w]),
 'so3.log': err(js['so3log'], [so3.log(so3.exp(x)) for x in w]),
 'se3.exp': err(js['se3exp'], [se3.exp(x) for x in xi]),
 'se3.log': err(js['se3log'], [se3.log(se3.exp(x)) for x in xi]),
 'se3.adjoint': err(js['adj'], [se3.adjoint(se3.exp(x)) for x in xi]),
 'fk': err(js['fk'], [arm.fk(x) for x in th]),
 'space_jacobian': err(js['Js'], [arm.space_jacobian(x) for x in th]),
 'body_jacobian': err(js['Jb'], [arm.body_jacobian(x) for x in th]),
 'screw_interpolate': err(js['screw'], [se3.screw_interpolate(se3.exp(xi[i]), se3.exp(xi[i+4]), .37) for i in range(4)]),
 'decoupled_interpolate': err(js['dec'], [se3.decoupled_interpolate(se3.exp(xi[i]), se3.exp(xi[i+4]), .37) for i in range(4)]),
 'winding_signature': err(js['wind'], homotopy.winding_signature(path, obs)),
}
for k,v in res.items(): print(f'{k:24s} max |JS - Python| = {v:.2e}')
print('reduced_word  JS', js['word'], ' Py', list(homotopy.reduced_word(path, obs)))
print('JS analytic vs finite-diff Jacobian:', js['jacErr'])
print('JS numerical IK residuals:', js['ik'])
print('near-pi log:', js['pi'])
