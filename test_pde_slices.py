"""Read-only, independent tests for generic PDE slice policies."""
import copy,json,unittest
import numpy as np
from pde_methods import calculate
from pde_slices import source,derive,digest
from test_pde import steady,time

class SliceTests(unittest.TestCase):
 def test_frozen_inputs_and_no_source_mutation(self):
  p=steady();r=calculate(p);before=copy.deepcopy(r);s=source(r,p)
  p['left_gamma']='999';r['pde_inputs']['left_gamma']='888'
  self.assertEqual(s['inputs']['left_gamma'],'x^2+y^2')
  derive(s,'y','.5','u_x')
  self.assertEqual(s['result'],before)
 def test_central_one_sided_reconstruction(self):
  s=source(calculate(steady()))
  out=derive(s,'y','.5','u_x')
  np.testing.assert_allclose([r[2] for r in out['table']['rows']],[-0.,.5,1,1.5,2],atol=1e-12)
  self.assertIn('Forward',out['table']['rows'][0][6]);self.assertIn('Backward',out['table']['rows'][-1][6])
  np.testing.assert_allclose([r[2] for r in derive(s,'x','.5','u_y')['table']['rows']],[0,.5,1,1.5,2],atol=1e-12)
 def test_coordinate_vs_outward_and_robin_labels(self):
  for convention,gamma in [('Coordinate','x^2+y^2+2*x'),('Outward normal','x^2+y^2-2*x')]:
   r=calculate(steady(boundary_direction=convention,left_alpha='1',left_beta='1',left_gamma=gamma))
   out=derive(source(r),'y','.5','u_x','Use boundary data where determined')
   self.assertAlmostEqual(out['table']['rows'][0][2],0)
   self.assertIn('Robin-derived',out['table']['rows'][0][6])
 def test_corner_boundary_selection_does_not_rewrite_solution(self):
  # Manufactured boundary derivative inconsistent at Dirichlet-priority corner:
  # bottom is u=x^2+y^2 while left asks ux=7. It is intentionally not reconciled.
  r=calculate(steady(left_alpha='0',left_beta='1',left_gamma='7'))
  s=source(r);finger=digest(r);o=derive(s,'y','0','u_x','Use boundary data where determined')
  self.assertEqual(o['table']['rows'][0][2],7)
  self.assertIn('Dirichlet/derivative corner',o['table']['rows'][0][-1])
  self.assertEqual(digest(r),finger)
  self.assertNotEqual(o['table']['rows'][0][3],7)
 def test_legacy_parameters_verified_without_rerun(self):
  p=steady();r=calculate(p);del r['pde_inputs']
  o=derive(source(r,p),'y','.5','u','Use boundary data where determined')
  self.assertIn('Legacy',o['boundary_provenance'])
  p['left_gamma']='123'
  with self.assertRaisesRegex(ValueError,'do not match'):
   derive(source(r,p),'y','.5','u_x','Use boundary data where determined')
  self.assertIsNotNone(derive(source(r,p),'y','.5','u_x')['table'])
 def test_oblique_normal_does_not_specify_component(self):
  edges='0;0;1;0;1;0;2*x-y\n1;0;1;.5;1;0;2*x-y\n1;.5;.5;1;0;1;1/sqrt(2)\n.5;1;0;1;1;0;2*x-y\n0;1;0;0;1;0;2*x-y'
  r=calculate(steady(edges=edges,G='0',slice_y='.5'))
  o=derive(source(r),'y','.75','u_x','Use boundary data where determined')
  end=o['table']['rows'][-1]
  self.assertIsNone(end[4]);self.assertAlmostEqual(end[2],2)
  self.assertIn('does not determine',end[-1])
 def test_boundary_constraints_conflict_returns_na(self):
  # Change verified equations and corresponding inputs together to model two
  # inconsistent repeated normal constraints; helper tested directly.
  from pde_slices import candidates
  from pde_methods import fn
  bd=[dict(id=str(i),a=(0,0),b=(0,1),normal=[1,0],funcs=[fn(v)[1] for v in ['0','1',str(g)]]) for i,g in enumerate([1,2])]
  val,label,notes,conflict=candidates(bd,'steady',(0,.5),0,'u_x')
  self.assertIsNone(val);self.assertTrue(conflict)
 def test_two_normals_determine_gradient(self):
  from pde_slices import candidates
  from pde_methods import fn
  bd=[dict(id=str(i),a=(0,0),b=(1,1),normal=n,funcs=[fn(v)[1] for v in ['0','1',str(g)]]) for i,(n,g) in enumerate([([1,1],3),([1,-1],1)])]
  val,_,_,conflict=candidates(bd,'steady',(.5,.5),0,'u_x')
  self.assertFalse(conflict);self.assertAlmostEqual(val,2)
 def test_transient_slice_and_trace(self):
  r=calculate(time(dt='.025',time_right_alpha='0',time_right_beta='1',time_right_gamma='2'))
  s=source(r);o=derive(s,'t','.1','u_x','Compare both')
  np.testing.assert_allclose([v[2] for v in o['table']['rows']],[0,.5,1,1.5,2],atol=1e-12)
  self.assertIn('Prescribed',o['table']['rows'][-1][6]);self.assertEqual(len(o['chart']['curves']),2)
  trace=derive(s,'x','.5','u')
  np.testing.assert_allclose([v[2] for v in trace['table']['rows']],[.25,.275,.3,.325,.35])
  with self.assertRaisesRegex(ValueError,'unavailable'):derive(s,'t','0','u_y')
 def test_off_grid_and_unsolved_rejected(self):
  s=source(calculate(steady()))
  with self.assertRaisesRegex(ValueError,'stored grid'):derive(s,'y','.123','u_x')
  with self.assertRaisesRegex(ValueError,'no solved'):derive(source(calculate(dict(steady(),equations_only=True))))
 def test_u_uses_prescribed_values_and_labels(self):
  o=derive(source(calculate(steady())),'y','.5','u','Use boundary data where determined')
  self.assertAlmostEqual(o['table']['rows'][0][2],.25)
  self.assertIn('Prescribed u',o['table']['rows'][0][6])
  json.dumps(o,allow_nan=False)

if __name__=='__main__':unittest.main()
