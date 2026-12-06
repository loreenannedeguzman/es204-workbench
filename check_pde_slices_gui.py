"""Separate-viewer GUI and export checks; all writes stay in the test output folder."""
from pathlib import Path
import copy,csv,json,importlib.machinery
import tkinter as tk
from unittest.mock import patch
from pde_methods import calculate
from pde_slice_ui import SliceWindow
from pde_slices import digest
from test_pde import steady

module=importlib.machinery.SourceFileLoader('slice_app',str(Path(__file__).with_name('ES204_App.pyw'))).load_module()
root=tk.Tk();root.withdraw();app=module.App(root)
out=Path(__file__).with_name('slice_test_output');out.mkdir(exist_ok=True)
view=None
try:
 p=steady(left_alpha='0',left_beta='1',left_gamma='2')
 result=calculate(p)
 app.result=result;app.history=copy.deepcopy(result['tables']);app.datasets=copy.deepcopy(result['datasets'])
 before=dict(inputs=app.inputs(),result=copy.deepcopy(app.result),history=copy.deepcopy(app.history),datasets=copy.deepcopy(app.datasets))
 view=SliceWindow(app);view.window.withdraw()
 view.fixed.set('y');view.location.set('0');view.quantity.set('u_x');view.policy.set('Compare both')
 errors=[]
 with patch('pde_slice_ui.messagebox.showerror',side_effect=lambda *a,**k:errors.append(a)):
  view.generate()
 assert not errors,errors
 assert view.output['table']['rows'][0][2]==2
 assert 'Dirichlet/derivative corner' in view.output['table']['rows'][0][-1]
 for ext in ('csv','png','txt','json'):
  with patch('pde_slice_ui.filedialog.asksaveasfilename',return_value=str(out/('slice.'+ext))):view.export(ext)
 assert len(list(csv.reader((out/'slice.csv').open(encoding='utf-8-sig'))))==6
 assert 'u_x' in (out/'slice.csv').read_text(encoding='utf-8-sig')
 assert 'Boundary value differs' in (out/'slice.txt').read_text(encoding='utf-8')
 assert json.loads((out/'slice.json').read_text())['source_fingerprint']==digest(result)
 assert app.inputs()==before['inputs'] and app.result==before['result'] and app.history==before['history'] and app.datasets==before['datasets']
 # Legacy session: its stored inputs are checked against its result equations.
 legacy=copy.deepcopy(result);del legacy['pde_inputs']
 session=dict(session_version=1,inputs={'pde_'+k:v for k,v in p.items()},result=legacy,history=[],datasets=[],tab=10)
 saved=out/'legacy_session.json';saved.write_text(json.dumps(session),encoding='utf-8');raw=saved.read_bytes()
 with patch('pde_slice_ui.filedialog.askopenfilename',return_value=str(saved)):view.load_source()
 view.location.set('0');view.policy.set('Use boundary data where determined');view.generate()
 assert view.output['table']['rows'][0][2]==2
 with patch('pde_slice_ui.filedialog.asksaveasfilename',return_value=str(saved)),patch('pde_slice_ui.messagebox.showerror',side_effect=lambda *a,**k:errors.append(a)):view.export('json')
 assert errors and saved.read_bytes()==raw
 assert app.inputs()==before['inputs'] and app.result==before['result'] and app.history==before['history'] and app.datasets==before['datasets']
 print('PASS: separate viewer, boundary/source labels, comparison plot, CSV/PNG/report/JSON exports, legacy session validation, original-session overwrite protection, and unchanged main inputs/result/history/datasets.')
finally:
 if view:view.window.destroy()
 app.close()
