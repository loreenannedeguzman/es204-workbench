"""PDE inputs; defaults are neutral coefficients, not exercise solutions."""
from tkinter import ttk

def build(app,ScrollForm):
    form=ScrollForm(app.tabs);app.tabs.add(form,text='PDE');p=form.body
    app.hint(p,'Linear PDEs: classification, 2D elliptic finite differences, and 1D heat/wave evolution. Enter your own problem. Show equations previews the steady system or first time step.')
    app.field(p,'pde_mode','Workflow','Classify / stencils',choices=['Classify / stencils','Elliptic 2D','Heat','Wave','Hyperbolic 1D'])
    ttk.Button(p,text='Show equations',command=lambda:app.run(equations_only=True)).pack(fill='x',pady=3)
    from pde_slice_ui import open_window
    ttk.Button(p,text='Slice / derivative table and plot...',command=lambda:open_window(app)).pack(fill='x',pady=4)
    groups={}
    def group(name):
        f=ttk.LabelFrame(p,text=name);groups[name]=f;return f
    def field(f,key,label,value='',choices=None):app.field(f,'pde_'+key,label,value,choices)
    def text(f,key,label,n=3):app.text(f,'pde_'+key,label,n)
    g=group('Second-order equation')
    app.hint(g,'A*u_xx + B*u_xy + C*u_yy + D*u_x + E*u_y + F*u = G. Expressions in x,y. B is the coefficient of u_xy (not 2*u_xy). Expand divergence-form derivatives first.')
    for key,default in zip('ABCDEFG',['1','0','1','0','0','0','0']):field(g,key,key+'(x,y)',default)
    g=group('Classification and derivative practice')
    text(g,'points','Classification points: x,y per line')
    field(g,'difference','Derivative practice scheme','Central',choices=['Central','Forward','Backward'])
    field(g,'sample_function','Optional u(x,y) to compare FD derivatives with analytic derivatives')
    g=group('Grid')
    for key,label,value in [('xmin','Left x','0'),('xmax','Right x','1'),('hx','Spatial step hx','.1'),('ymin','Bottom y (2D)','0'),('ymax','Top y (2D)','1'),('hy','Spatial step hy (2D or derivative practice)','.1')]:field(g,key,label,value)
    g=group('Steady boundaries and geometry')
    field(g,'boundary_direction','Rectangle derivative convention','Coordinate',choices=['Coordinate','Outward normal'])
    app.hint(g,'For a rectangle: alpha*u + beta*D_b(u) = gamma. Coordinate means increasing x on left/right and increasing y on bottom/top. Coefficients may depend on x,y. Dirichlet takes precedence at corners; two derivative conditions are averaged there.')
    for side in ('left','right','bottom','top'):
        for key,default in [('alpha','1'),('beta','0'),('gamma','0')]:field(g,side+'_'+key,side.title()+' '+key,default)
    text(g,'edges','Optional convex polygon: x1;y1;x2;y2;alpha;beta;gamma per edge, counterclockwise closed chain. Overrides rectangle BCs. Beta always multiplies OUTWARD normal derivative.',5)
    app.hint(g,'Polygon vertices must lie on the grid. Interior stencils must remain inside the domain; cut cells and nonconforming grids are rejected. A normal derivative is n_x*u_x+n_y*u_y.')
    field(g,'slice_y','Plot u and u_x along this grid y coordinate','0')
    g=group('Evolution equation')
    app.hint(g,'Heat: d*u_t = a*u_xx + b*u_x + c*u + mixed*u_xt + source. Wave / Hyperbolic 1D: m*u_tt + d*u_t = the same right side. Use x for space, t for time; coefficients can depend on x,t.')
    for key,label,default in [('m','Second-order mass m(x,t)','1'),('d','Coefficient d(x,t) of u_t','1'),('a','Coefficient a(x,t) of u_xx','1'),('b','Coefficient b(x,t) of u_x','0'),('c','Coefficient c(x,t) of u','0'),('mixed','Coefficient of u_xt','0'),('source','Source f(x,t)','0')]:field(g,key,label,default)
    app.hint(g,'For undamped second-order evolution, enter d=0. Hyperbolic 1D accepts a<0 only if mixed^2+4*m*a>=0 and m>0. It reports characteristic directions and sampled Fourier growth. Warn and run permits a formal calculation, not a claim of stability. Heat ignores m.')
    g=group('Time grid and method')
    for key,label,default in [('tmin','Initial time','0'),('tmax','Final time','1'),('dt','Time step','.01')]:field(g,key,label,default)
    field(g,'time_method','Method','Explicit',choices=['Explicit','Weighted implicit'])
    field(g,'theta','OLD-level spatial weight theta (implicit only)','.5')
    field(g,'reaction','Reaction c*u treatment','Old level',choices=['Old level','Weighted'])
    field(g,'stability','Stability / characteristic diagnostic policy','Reject unsafe',choices=['Reject unsafe','Warn and run'])
    app.hint(g,'Theta=0.5 averages old/new spatial derivatives. Coefficients/source are evaluated at the old time. Old-level reaction follows the lesson convention. Mixed u_xt requires a coupled solve even in Explicit mode. No blanket stability guarantee is made.')
    field(g,'report_step','Worked time-step index (1 = first; choose any step when solving)','1')
    g=group('Initial and boundary data')
    field(g,'initial_mode','Heat initial condition','Function',choices=['Function','Relation'])
    field(g,'ic','Initial u(x,t0), function of x','0')
    field(g,'velocity','Second-order initial u_t(x,t0), function of x','0')
    app.hint(g,'Heat Relation mode uses alpha(x)*u + beta(x)*u_t = gamma(x) at t0, substitutes the PDE and solves for the initial grid. Requires mixed=0. Wave and Hyperbolic 1D require a function and velocity.')
    for key,default in [('ic_alpha','1'),('ic_beta','0'),('ic_gamma','0')]:field(g,key,key,default)
    field(g,'compatibility','Initial/boundary compatibility policy','Keep initial data',choices=['Keep initial data','Require compatibility'])
    app.hint(g,'Endpoint BCs: alpha*u + beta*u_x = gamma, with increasing-x derivative at BOTH ends. Expressions in x,t. Keep initial data retains the stated endpoint IC at t0 and applies BCs at t>t0, reporting discrepancies.')
    for side in ('left','right'):
        for key,default in [('alpha','1'),('beta','0'),('gamma','0')]:field(g,'time_'+side+'_'+key,side.title()+' '+key,default)
    field(g,'exact','Optional exact u(x,t) for an independent error comparison')
    g=group('Linear system solver')
    field(g,'solver','Solver','Direct',choices=['Direct','Jacobi','Gauss-Seidel','SOR'])
    field(g,'initial','Iteration initial vector, blank = zeros')
    for key,label,default in [('omega','SOR omega','1.1'),('tolerance','Stopping tolerance','1e-8'),('limit','Maximum iterations','1000')]:field(g,key,label,default)
    field(g,'criterion','Stopping criterion','Residual',choices=['Residual','Absolute update','Relative update %'])
    field(g,'comparison','Stopping comparison','<',choices=['<','<='])
    ttk.Button(p,text='Run PDE workflow',command=app.run).pack(fill='x',pady=5)
    def refresh(*_):
        mode=app.fields['pde_mode'].get()
        visible={'Grid'}
        if mode in ('Classify / stencils','Elliptic 2D'):visible.add('Second-order equation')
        if mode=='Classify / stencils':visible.add('Classification and derivative practice')
        if mode=='Elliptic 2D':visible.update(['Steady boundaries and geometry','Linear system solver'])
        if mode in ('Heat','Wave','Hyperbolic 1D'):visible.update(['Evolution equation','Time grid and method','Initial and boundary data','Linear system solver'])
        for name,f in groups.items():f.pack_forget()
        for name,f in groups.items():
            if name in visible:f.pack(fill='x',padx=3,pady=5)
    app.fields['pde_mode'].trace_add('write',refresh);refresh()
