"""Hidden-window test of actual PDE worker, plots, rendered equations, exports and session persistence."""
from pathlib import Path
import importlib.machinery
import tkinter as tk
from unittest.mock import patch
import time,json
import lesson_ui
from weak_ui import show,equation_image
from test_pde import steady,time as time_input
from PIL import Image,ImageDraw

module=importlib.machinery.SourceFileLoader('pde_app',str(Path(__file__).with_name('ES204_App.pyw'))).load_module()
root=tk.Tk();root.withdraw();app=module.App(root)
out=Path(__file__).with_name('pde_test_output');out.mkdir(exist_ok=True)
def run(params,preview=False):
 app.tabs.select(10)
 for key,value in params.items():
  name='pde_'+key
  if name in app.fields:app.fields[name].set(value)
  elif name in app.texts:app.texts[name].delete('1.0','end');app.texts[name].insert('1.0',value)
 errors=[]
 with patch.object(module.messagebox,'showwarning'), patch.object(module.messagebox,'showerror',side_effect=lambda *args:errors.append(args)):
  app.run(equations_only=preview);deadline=time.monotonic()+45
  while app.process is not None and time.monotonic()<deadline:root.update();time.sleep(.02)
 assert not errors,errors
 assert app.process is None and app.result.get('pde')
 for page in range((len(app.result['equations'])+23)//24):
  app.math_page=page;show(app,reset=False)
  assert 'Rendering unavailable' not in app.math_text.get('1.0','end'),app.math_text.get('1.0','end')
 return app.result
try:
 assert len(app.tabs.tabs())==11
 results=[]
 results.append(run(dict(mode='Classify / stencils',points='0,0\n1,1',sample_function='x^2+y^2')))
 results.append(run(steady(solver='Gauss-Seidel')))
 for i,c in enumerate(app.result['charts']):
  app.chart_choice.current(i);app.show_chart();app.figure.savefig(out/f'steady_{i}.png')
 results.append(run(time_input(dt='.025',solver='Direct')))
 for i,c in enumerate(app.result['charts']):
  app.chart_choice.current(i);app.show_chart();app.figure.savefig(out/f'heat_{i}.png')
 from test_hyperbolic import HyperbolicTests
 results.append(run(HyperbolicTests().problem(time_method='Weighted implicit',theta='.5')))
 results.append(run(time_input(mode='Wave',d='0',dt='.05',source='0',velocity='0',time_method='Weighted implicit',time_left_gamma='x^2+t^2',time_right_gamma='x^2+t^2')))
 before=app.inputs();result=app.result;history=app.history.copy();datasets=app.datasets.copy()
 saved=out/'session.json';tex=out/'equations.tex'
 with patch.object(lesson_ui.filedialog,'asksaveasfilename',return_value=str(saved)):lesson_ui.save_session(app)
 app.fields['pde_a'].set('bad')
 with patch.object(lesson_ui.filedialog,'askopenfilename',return_value=str(saved)):lesson_ui.load_session(app)
 assert app.inputs()==before and app.result==result and app.history==history and app.datasets==datasets
 with patch.object(lesson_ui.filedialog,'asksaveasfilename',return_value=str(tex)):lesson_ui.export_equations(app)
 content=tex.read_text(encoding='utf-8')
 assert 'ghost elimination' in content and 'bmatrix' in content
 old=json.loads(saved.read_text());old['inputs']={k:v for k,v in old['inputs'].items() if not k.startswith('pde_')};old['tab']=0;old['result']=None
 legacy=out/'legacy.json';legacy.write_text(json.dumps(old))
 with patch.object(lesson_ui.filedialog,'askopenfilename',return_value=str(legacy)):lesson_ui.load_session(app)
 assert app.fields['pde_mode'].get()=='Classify / stencils'
 # Selected actual Tk equation renderings, plus every equation checked above.
 chosen=[results[0]['equations'][1],results[1]['equations'][0],results[1]['equations'][4],results[2]['equations'][6],results[3]['equations'][7],results[3]['equations'][8]]
 images=[equation_image(eq) for eq in chosen]
 sheet=Image.new('RGB',(max(im.width for im in images)+40,sum(im.height+50 for im in images)+20),'white')
 draw=ImageDraw.Draw(sheet);top=10
 for eq,im in zip(chosen,images):
  draw.text((20,top),eq['title'],fill='black');sheet.paste(im,(20,top+25),im);top+=im.height+50
 sheet.save(out/'rendered_working.png')
 print('PASS: 11 tabs, all five PDE workflows, all equation pages rendered, field/grid/stencil plots, LaTeX export, sessions and legacy loading.')
finally:app.close()
