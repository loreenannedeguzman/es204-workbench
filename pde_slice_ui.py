"""Independent slice viewer; never calls app.render or changes the main result/history."""
import csv
import json
from pathlib import Path
import tkinter as tk
from tkinter import ttk,filedialog,messagebox
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg,NavigationToolbar2Tk
from pde_slices import source,from_session,derive,draw_slice,POLICIES

class SliceWindow:
    def __init__(self,app):
        self.app=app;self.source=None;self.output=None;self.protected=set()
        self.window=tk.Toplevel(app.root);self.window.title('PDE slice / derivative — separate output')
        self.window.geometry('1100x760');self.window.minsize(800,560)
        self.window.columnconfigure(0,weight=1);self.window.rowconfigure(4,weight=1)
        bar=ttk.Frame(self.window,padding=8);bar.grid(row=0,column=0,sticky='ew')
        ttk.Button(bar,text='Use current PDE result',command=self.use_current).pack(side='left')
        ttk.Button(bar,text='Load source session…',command=self.load_source).pack(side='left',padx=6)
        self.source_label=tk.StringVar(value='Choose a computed PDE result or a saved session.')
        source_text=ttk.Label(self.window,textvariable=self.source_label,wraplength=1000,padding=8);source_text.grid(row=1,column=0,sticky='ew')
        options=ttk.Frame(self.window,padding=8);options.grid(row=2,column=0,sticky='ew')
        self.fixed=tk.StringVar(value='y');self.location=tk.StringVar(value='0');self.quantity=tk.StringVar(value='u_x');self.policy=tk.StringVar(value=POLICIES[0])
        for label,var,choices,width in [('Fixed coordinate',self.fixed,['x','y','t'],8),('Slice coordinate',self.location,None,12),('Quantity',self.quantity,['u','u_x','u_y'],8),('Value source',self.policy,POLICIES,35)]:
            f=ttk.Frame(options);f.pack(side='left',padx=(0,10));ttk.Label(f,text=label).pack(anchor='w')
            if choices:ttk.Combobox(f,textvariable=var,values=choices,state='readonly',width=width).pack()
            else:ttk.Entry(f,textvariable=var,width=width).pack()
        ttk.Button(options,text='Generate slice',command=self.generate).pack(side='left',padx=6)
        self.status=tk.StringVar(value='No interpolation or PDE rerun. Boundary selections are explicit; conflicting conditions are N/A.')
        status_text=ttk.Label(self.window,textvariable=self.status,wraplength=1020,padding=8);status_text.grid(row=3,column=0,sticky='ew')
        tabs=ttk.Notebook(self.window);tabs.grid(row=4,column=0,sticky='nsew',padx=8,pady=4)
        tf=ttk.Frame(tabs);pf=ttk.Frame(tabs);nf=ttk.Frame(tabs)
        tabs.add(tf,text='Derivative / value table');tabs.add(pf,text='Plot');tabs.add(nf,text='Sources and convention')
        self.tree=ttk.Treeview(tf,show='headings')
        vs=ttk.Scrollbar(tf,orient='vertical',command=self.tree.yview);hs=ttk.Scrollbar(tf,orient='horizontal',command=self.tree.xview)
        self.tree.configure(yscrollcommand=vs.set,xscrollcommand=hs.set)
        vs.pack(side='right',fill='y');hs.pack(side='bottom',fill='x');self.tree.pack(fill='both',expand=True)
        self.figure=Figure(figsize=(8,4.8),dpi=110,layout='constrained')
        self.canvas=FigureCanvasTkAgg(self.figure,master=pf)
        toolbar=NavigationToolbar2Tk(self.canvas,pf,pack_toolbar=False);toolbar.pack(side='bottom',fill='x')
        self.canvas.get_tk_widget().pack(fill='both',expand=True)
        self.notes=tk.Text(nf,wrap='word',font=('Segoe UI',11),padx=12,pady=12);self.notes.pack(fill='both',expand=True)
        exports=ttk.Frame(self.window,padding=8);exports.grid(row=5,column=0,sticky='ew')
        exports.columnconfigure((0,1),weight=1)
        self.export_buttons=[]
        for i,(label,kind) in enumerate([('Export table CSV…','csv'),('Export plot PNG…','png'),('Export slice report…','txt'),('Save separate slice JSON…','json')]):
            button=ttk.Button(exports,text=label,command=lambda k=kind:self.export(k))
            button.grid(row=i//2,column=i%2,sticky='ew',padx=3,pady=2)
            self.export_buttons.append(button)
        def resized(event):
            if event.widget is self.window:
                source_text.configure(wraplength=max(300,event.width-32))
                status_text.configure(wraplength=max(300,event.width-32))
        self.window.bind('<Configure>',resized,add='+')
        if (app.result or {}).get('pde'):self.use_current()

    def set_source(self,s):
        from pde_slices import geometry
        kind,_,_,_,axis=geometry(s)
        self.source=s;self.output=None;self.tree.delete(*self.tree.get_children())
        self.figure.clear();self.canvas.draw_idle();self.notes.delete('1.0','end')
        self.fixed.set('t' if kind=='transient' else 'y');self.location.set(str(float(axis[-1])) if kind=='transient' else ('0' if min(axis)<=0<=max(axis) else str(float(axis[0]))))
        self.source_label.set(s['label']+' | source fingerprint '+s['fingerprint'][:12])
        self.status.set('Source captured without altering the main result. Choose the slice and source policy, then Generate slice.')

    def use_current(self):
        try:self.set_source(source(self.app.result,self.app.inputs(),'Current PDE result (snapshot)'))
        except Exception as err:messagebox.showerror('PDE slice',str(err),parent=self.window)

    def load_source(self):
        path=filedialog.askopenfilename(parent=self.window,title='Load source PDE session (read-only)',filetypes=[('Workbench session','*.json')])
        if not path:return
        try:
            data=json.loads(Path(path).read_text(encoding='utf-8-sig'))
            s=from_session(data,'Saved session: '+Path(path).name)
            self.set_source(s);self.protected.add(str(Path(path).resolve()))
        except Exception as err:messagebox.showerror('PDE source session',str(err),parent=self.window)

    def generate(self):
        if self.source is None:messagebox.showinfo('PDE slice','Choose a source first.',parent=self.window);return
        try:
            r=derive(self.source,self.fixed.get(),self.location.get(),self.quantity.get(),self.policy.get())
        except Exception as err:messagebox.showerror('PDE slice',str(err),parent=self.window);return
        self.output=r;self.tree.delete(*self.tree.get_children())
        columns=r['table']['columns'];names=[str(i) for i in range(len(columns))]
        self.tree.configure(columns=names)
        for name,label in zip(names,columns):
            self.tree.heading(name,text=label);self.tree.column(name,width=160 if label!='notes' else 520,stretch=False)
        for row in r['table']['rows']:
            self.tree.insert('','end',values=['N/A' if v is None else f'{v:.12g}' if isinstance(v,float) else str(v) for v in row])
        self.figure.clear();draw_slice(self.figure.add_subplot(111),r['chart']);self.canvas.draw_idle()
        self.notes.delete('1.0','end');self.notes.insert('end',self.report())
        self.status.set(r['caption']+(' Review Sources and convention for corner/conflict notes.' if r['warnings'] else ''))

    def report(self):
        r=self.output
        lines=[r['title'],'Source: '+r['source_label'],'Source fingerprint: '+r['source_fingerprint'],
               'Boundary provenance: '+r['boundary_provenance'],'Policy: '+r['settings']['policy'],r['caption']]
        lines+=['WARNING: '+w for w in r['warnings']]
        lines+=['\t'.join(r['table']['columns'])]
        lines+=['\t'.join('N/A' if v is None else str(v) for v in row) for row in r['table']['rows']]
        return '\n\n'.join(lines[:6])+'\n\n'+'\n'.join(lines[6:])

    def export(self,kind):
        if self.output is None:messagebox.showinfo('PDE slice','Generate a slice first.',parent=self.window);return
        title=self.output['title'].replace(' along ','_').replace('=','_')
        path=filedialog.asksaveasfilename(parent=self.window,initialfile='PDE_slice_'+title+'.'+kind,defaultextension='.'+kind,filetypes=[(kind.upper(),'*.'+kind)])
        if not path:return
        try:
            p=Path(path)
            if str(p.resolve()) in self.protected:raise ValueError('Choose a new output file; the source session is protected.')
            if p.exists() and p.suffix.lower()=='.json':
                try:existing=json.loads(p.read_text(encoding='utf-8-sig'))
                except (ValueError,UnicodeError):existing={}
                if isinstance(existing,dict) and existing.get('session_version')==1:raise ValueError('A workbench session cannot be overwritten by a slice export. Choose a new filename.')
            if kind=='csv':
                with p.open('w',encoding='utf-8-sig',newline='') as f:
                    writer=csv.writer(f);writer.writerow(self.output['table']['columns'])
                    writer.writerows([['N/A' if v is None else v for v in row] for row in self.output['table']['rows']])
            elif kind=='png':self.figure.savefig(p,dpi=200,bbox_inches='tight')
            elif kind=='txt':p.write_text(self.report(),encoding='utf-8')
            else:p.write_text(json.dumps(self.output,indent=2,allow_nan=False),encoding='utf-8')
            self.status.set('Saved separate slice output: '+str(p))
        except Exception as err:messagebox.showerror('Slice export',str(err),parent=self.window)

def open_window(app):
    if app.process is not None:
        messagebox.showinfo('PDE slice','Wait for the current calculation or cancel it before taking a result snapshot.');return
    return SliceWindow(app)
