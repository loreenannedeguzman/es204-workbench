from types import SimpleNamespace
import tkinter as tk
from pde_slice_ui import SliceWindow
root=tk.Tk();root.withdraw()
v=SliceWindow(SimpleNamespace(root=root,result=None))
v.window.attributes('-alpha',0)
v.status.set('Boundary data used where the requested quantity is uniquely determined; otherwise nodal reconstruction. Conflicting boundary constraints are N/A. Lines connect tabulated points; no fit or interpolation is applied. Review Sources and convention for corner/conflict notes.')
for size in ('800x560','1100x760'):
 v.window.geometry(size)
 v.window.update()
 for b in v.export_buttons:
  x=b.winfo_rootx()-v.window.winfo_rootx();y=b.winfo_rooty()-v.window.winfo_rooty()
  assert b.winfo_ismapped() and x>=0 and y>=0
  assert x+b.winfo_width()<=v.window.winfo_width()
  assert y+b.winfo_height()<=v.window.winfo_height(),(size,y,b.winfo_height())
 print('PASS all four export buttons visible at',size)
v.window.destroy();root.destroy()
