"""Independent manufactured-solution and failure-mode checks; no exercise presets."""
import json
import unittest
import numpy as np
from pde_methods import calculate,expression,transient,elliptic

def steady(**kw):
 p=dict(mode='Elliptic 2D',xmin='0',xmax='1',ymin='0',ymax='1',hx='.25',hy='.25',A='1',B='0',C='1',D='0',E='0',F='0',G='4',slice_y='.5')
 for side in ('left','right','bottom','top'):p.update({side+'_alpha':'1',side+'_beta':'0',side+'_gamma':'x^2+y^2'})
 p.update(kw);return p

def time(**kw):
 p=dict(mode='Heat',xmin='0',xmax='1',hx='.25',tmin='0',tmax='.1',dt='.05',a='1',d='1',b='0',c='0',mixed='0',source='-1',ic='x^2',time_method='Explicit')
 for side in ('left','right'):p.update({'time_'+side+'_alpha':'1','time_'+side+'_beta':'0','time_'+side+'_gamma':'x^2+t'})
 p.update(kw);return p

def table(r,part):return next(t['rows'] for t in r['tables'] if t['title'].startswith(part))
class PDETests(unittest.TestCase):
 def test_parser_rejects_code_and_unexpected_variables(self):
  for s in ["__import__('os')","x.__class__","[x][0]","sin(x,2)","x**1000"]:
   with self.assertRaises(ValueError):expression(s)
 def test_classification_local_and_degenerate(self):
  r=calculate(dict(mode='Classify / stencils',A='x',C='1',points='-1,0\n0,0\n1,0',sample_function='x^2+y^2'))
  self.assertEqual([v[-1] for v in table(r,'Local')],['Hyperbolic','Parabolic','Elliptic'])
  r=calculate(dict(mode='Classify / stencils',A='0',B='0',C='0',points='0,0'))
  self.assertEqual(table(r,'Local')[0][-1],'Degenerate / lower order')
 def test_fd_mixed_and_first_derivatives(self):
  r=calculate(dict(mode='Classify / stencils',points='.5,.7',sample_function='3*x*y+x^2',hx='.1',hy='.2'))
  self.assertLess(max(abs(v[-1]) for v in table(r,'Finite differences')),1e-12)
 def test_dirichlet_quadratic(self):
  r=elliptic(steady())
  for _,xx,yy,u in table(r,'Steady PDE'):self.assertAlmostEqual(u,xx*xx+yy*yy,places=12)
  json.dumps(r,allow_nan=False)
 def test_mixed_variable_coefficients(self):
  p=steady(A='1+x',B='.3',C='2+y',D='1',E='-2',F='-.4',G='2*(1+x)+.6+4*(2+y)+(2*x+2*y)-2*(2*x+4*y)-.4*(x^2+2*x*y+2*y^2)')
  for side in ('left','right','bottom','top'):p[side+'_gamma']='x^2+2*x*y+2*y^2'
  r=elliptic(p)
  for _,xx,yy,u in table(r,'Steady PDE'):self.assertAlmostEqual(u,xx*xx+2*xx*yy+2*yy*yy,places=11)
 def test_coordinate_robin(self):
  p=steady(left_alpha='2',left_beta='1',left_gamma='2*(x^2+y^2)+2*x',right_alpha='0',right_beta='1',right_gamma='2*x')
  r=elliptic(p)
  for _,xx,yy,u in table(r,'Steady PDE'):self.assertAlmostEqual(u,xx*xx+yy*yy,places=11)
 def test_outward_robin(self):
  r=elliptic(steady(boundary_direction='Outward normal',left_alpha='1',left_beta='1',left_gamma='x^2+y^2-2*x'))
  for _,xx,yy,u in table(r,'Steady PDE'):self.assertAlmostEqual(u,xx*xx+yy*yy,places=11)
 def test_polygon_normal_boundary(self):
  edges='0;0;1;0;1;0;2*x-y\n1;0;1;.5;1;0;2*x-y\n1;.5;.5;1;1;1;2*x-y+1/sqrt(2)\n.5;1;0;1;1;0;2*x-y\n0;1;0;0;1;0;2*x-y'
  r=elliptic(steady(edges=edges,G='0',slice_y='.5'))
  for _,xx,yy,u in table(r,'Steady PDE'):self.assertAlmostEqual(u,2*xx-yy,places=11)
 def test_singular_neumann(self):
  p=steady(G='0')
  for side in ('left','right','bottom','top'):p.update({side+'_alpha':'0',side+'_beta':'1',side+'_gamma':'0'})
  with self.assertRaisesRegex(ValueError,'singular'):elliptic(p)
 def test_conflicting_corner(self):
  with self.assertRaisesRegex(ValueError,'Conflicting'):elliptic(steady(left_gamma='99'))
 def test_nondiscrete_endpoint(self):
  with self.assertRaises(ValueError):elliptic(steady(hx='.3'))
 def test_iteration_matches_direct(self):
  direct=np.array(table(elliptic(steady()),'Steady PDE'))[:,-1]
  for method in ('Jacobi','Gauss-Seidel','SOR'):
   r=elliptic(steady(solver=method,tolerance='1e-10',omega='1.1'))
   np.testing.assert_allclose(np.array(table(r,'Steady PDE'))[:,-1],direct,atol=1e-10)
 def test_heat_exact_polynomial_all_weights(self):
  for method,theta in [('Explicit','1'),('Weighted implicit','.5'),('Weighted implicit','0')]:
   r=transient(time(time_method=method,theta=theta,dt='.025'))
   grid=r['pde_grid']
   np.testing.assert_allclose(grid['u'],np.array(grid['x'])[None,:]**2+np.array(grid['t'])[:,None],atol=1e-12)
 def test_heat_mixed_mass_matrix(self):
  # u=x*t+x^2; ut=x; uxt=1; uxx=2.
  p=time(mixed='.2',source='x-2-.2',ic='x^2',time_left_gamma='x*t+x^2',time_right_gamma='x*t+x^2')
  r=transient(p);g=r['pde_grid'];xx=np.array(g['x']);tt=np.array(g['t'])
  np.testing.assert_allclose(g['u'],xx[None,:]*tt[:,None]+xx[None,:]**2,atol=1e-11)
 def test_wave_nonzero_velocity_damping_mixed(self):
  # u=x^2+t^2+3*t*x; utt=2; ut=2t+3x; uxx=2; uxt=3.
  r=transient(time(mode='Wave',m='2',d='.4',mixed='.1',source='4+.4*(2*t+3*x)-2-.3',ic='x^2',velocity='3*x',time_left_gamma='x^2+t^2+3*t*x',time_right_gamma='x^2+t^2+3*t*x',time_method='Explicit'))
  g=r['pde_grid'];xx=np.array(g['x'])[None,:];tt=np.array(g['t'])[:,None]
  np.testing.assert_allclose(g['u'],xx**2+tt**2+3*tt*xx,atol=1e-11)
 def test_wave_implicit_initial_ghost_elimination(self):
  r=transient(time(mode='Wave',m='1',d='0',source='0',velocity='0',time_method='Weighted implicit',theta='.5',time_left_gamma='x^2+t^2',time_right_gamma='x^2+t^2'))
  g=r['pde_grid'];np.testing.assert_allclose(g['u'],np.array(g['x'])[None,:]**2+np.array(g['t'])[:,None]**2,atol=1e-12)
 def test_transient_neumann_second_order_denominator(self):
  r=transient(time(dt='.025',time_right_alpha='0',time_right_beta='1',time_right_gamma='2'))
  g=r['pde_grid'];np.testing.assert_allclose(g['u'],np.array(g['x'])[None,:]**2+np.array(g['t'])[:,None],atol=1e-12)
 def test_initial_relation(self):
  # u0=x^2, ut=1; alpha*u+beta*ut=x^2+1
  r=transient(time(initial_mode='Relation',ic_alpha='1',ic_beta='1',ic_gamma='x^2+1',dt='.025'))
  np.testing.assert_allclose(r['pde_grid']['u'][0],np.array(r['pde_grid']['x'])**2,atol=1e-12)
 def test_unsafe_explicit_rejected(self):
  with self.assertRaisesRegex(ValueError,'limit fails'):transient(time(dt='.05'))
 def test_initial_mismatch_is_not_overwritten(self):
  r=transient(time(ic='5',dt='.025'))
  np.testing.assert_equal(r['pde_grid']['u'][0],[5]*5)
  self.assertTrue(any('disagree' in w for w in r['warnings']))
  with self.assertRaisesRegex(ValueError,'disagree'):transient(time(ic='5',compatibility='Require compatibility'))
 def test_heat_eigenmode_convergence(self):
  errs=[]
  for h,dt in [('.1','.002'),('.05','.0005')]:
   r=transient(time(hx=h,dt=dt,tmax='.02',ic='sin(pi*x)',source='0',time_left_gamma='0',time_right_gamma='0'))
   g=r['pde_grid'];ref=np.exp(-np.pi**2*.02)*np.sin(np.pi*np.array(g['x']))
   errs.append(max(abs(np.array(g['u'][-1])-ref)))
  self.assertLess(errs[1],errs[0]/3)
 def test_report_step_and_preview(self):
  r=transient(time(dt='.025',report_step='3'))
  self.assertAlmostEqual(r['pde_system']['time'],.075)
  r=transient(time(dt='.025',equations_only=True))
  self.assertIn('pde_system',r);self.assertNotIn('pde_grid',r)
 def test_matrix_iteration_time(self):
  r=transient(time(dt='.025',time_method='Weighted implicit',solver='Gauss-Seidel',tolerance='1e-10'))
  g=r['pde_grid'];np.testing.assert_allclose(g['u'][-1],np.array(g['x'])**2+.1,atol=1e-10)
 def test_reaction_weight_is_explicitly_distinct(self):
  common=dict(mode='Heat',ic='1',a='0',c='2',source='0',tmax='.1',dt='.1',time_method='Weighted implicit',theta='.5',time_left_gamma='1',time_right_gamma='1')
  a=transient(time(**common,reaction='Old level'))['pde_grid']['u'][-1][2]
  b=transient(time(**common,reaction='Weighted'))['pde_grid']['u'][-1][2]
  self.assertAlmostEqual(a,1.2);self.assertAlmostEqual(b,1.1/.9)


 def test_forward_backward_derivative_practice(self):
  for scheme in ('Forward','Backward'):
   r=calculate(dict(mode='Classify / stencils',points='.5,.7',sample_function='3*x*y+x^2',hx='.1',hy='.2',difference=scheme))
   self.assertLess(max(abs(v[-1]) for v in table(r,'Finite differences')),1e-10)
 def test_explicit_wave_cfl_rejects(self):
  with self.assertRaisesRegex(ValueError,'limit fails'):
   transient(time(mode='Wave',d='0',a='16',tmax='.1',dt='.1'))
 def test_grid_conforming_polygon_required(self):
  with self.assertRaisesRegex(ValueError,'vertices'):
   elliptic(steady(edges='0;0;1;0;1;0;0\n1;0;.6;1;1;0;0\n.6;1;0;0;1;0;0'))
 def test_negative_boundary_convention_is_not_silently_changed(self):
  r=transient(time(dt='.025',time_left_alpha='1',time_left_beta='-1',time_left_gamma='t'))
  np.testing.assert_allclose(r['pde_grid']['u'][-1],np.array(r['pde_grid']['x'])**2+.1,atol=1e-12)
 def test_time_coefficients_are_evaluated_each_step(self):
  r=transient(time(dt='.025',a='1+t',source='1-2*(1+t)'))
  np.testing.assert_allclose(r['pde_grid']['u'][-1],np.array(r['pde_grid']['x'])**2+.1,atol=1e-12)

if __name__=='__main__':unittest.main()
