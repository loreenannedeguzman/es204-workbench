"""General linear PDE finite differences. Pure calculations; no exercise presets or file I/O."""
import ast
import math
import numpy as np
import sympy as sp
from fea_methods import equation, table, matrix_equation
from bvp_methods import iterative

x,y,t=sp.symbols('x y t')
VARS={'x':x,'y':y,'t':t,'pi':sp.pi,'e':sp.E}
FUN={'sin':sp.sin,'cos':sp.cos,'tan':sp.tan,'exp':sp.exp,'sqrt':sp.sqrt,'log':sp.log,'ln':sp.log,'abs':sp.Abs}

def expression(src, allowed=(x,y,t)):
    src=str(src).strip().replace('^','**')
    if not src or len(src)>700: raise ValueError('Enter a formula of 1–700 characters.')
    def read(n):
        if isinstance(n,ast.Constant) and type(n.value) in (int,float): return sp.Rational(str(n.value))
        if isinstance(n,ast.Name) and n.id in VARS: return VARS[n.id]
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.UAdd,ast.USub)):
            z=read(n.operand);return -z if isinstance(n.op,ast.USub) else z
        if isinstance(n,ast.BinOp):
            a,b=read(n.left),read(n.right)
            if isinstance(n.op,ast.Add):return a+b
            if isinstance(n.op,ast.Sub):return a-b
            if isinstance(n.op,ast.Mult):return a*b
            if isinstance(n.op,ast.Div):return a/b
            if isinstance(n.op,ast.Pow) and b.is_number and abs(float(b))<=50:return a**b
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id in FUN and len(n.args)==1 and not n.keywords:return FUN[n.func.id](read(n.args[0]))
        raise ValueError('Use arithmetic, x/y/t, pi, and supported functions only; powers must be numeric.')
    try: z=read(ast.parse(src,mode='eval').body)
    except (SyntaxError,TypeError,ZeroDivisionError) as err:raise ValueError('Invalid expression.') from err
    if z.free_symbols-set(allowed):raise ValueError('Unexpected variable in '+src)
    return z

def real(z):
    try:v=float(z)
    except (TypeError,ValueError,OverflowError) as err:raise ValueError('Expected a finite real value; check coefficient domains.') from err
    if not math.isfinite(v):raise ValueError('Nonfinite value; check domains, step size, and stability.')
    return v

def scalar(s):return real(expression(s,()))
def fn(s,variables=(x,y)):
    e=expression(s,variables); f=sp.lambdify(variables,e,'math')
    return e,lambda *v:real(f(*v))
def grid(a,b,h,min_intervals=2):
    a,b,h=map(scalar,(a,b,h))
    if h<=0 or b<=a:raise ValueError('Positive steps and increasing endpoints are required.')
    n=(b-a)/h
    if not np.isclose(n,round(n),rtol=1e-9,atol=1e-9):raise ValueError('The step must divide the interval exactly; endpoints are not silently adjusted.')
    n=round(n)
    if not min_intervals<=n<=2000:raise ValueError('Grid interval count is out of range.')
    return np.linspace(a,b,n+1),h

def output():return dict(pde=True,tables=[],charts=[],datasets=[],notes=[],equations=[],warnings=[])
def finish(o):
    o['notes'].extend('WARNING: '+w for w in o.get('warnings',[]))
    return o

def stencils(o):
    for title,text,latex in [
      ('Central first derivatives','Interior first derivatives on a rectangular grid.',r'D_xu_{i,j}=\frac{u_{i+1,j}-u_{i-1,j}}{2h_x},\quad D_yu_{i,j}=\frac{u_{i,j+1}-u_{i,j-1}}{2h_y}'),
      ('Central second derivatives','Second derivatives use three nodes in each coordinate direction.',r'D_{xx}u_{i,j}=\frac{u_{i-1,j}-2u_{i,j}+u_{i+1,j}}{h_x^2},\quad D_{yy}u_{i,j}=\frac{u_{i,j-1}-2u_{i,j}+u_{i,j+1}}{h_y^2}'),
      ('Mixed derivative','The diagonal four-node stencil; B multiplies u_xy, not 2u_xy.',r'D_{xy}u_{i,j}=\frac{u_{i+1,j+1}-u_{i+1,j-1}-u_{i-1,j+1}+u_{i-1,j-1}}{4h_xh_y}'),
      ('Boundary first derivatives','Second-order one-sided first derivatives have denominator 2h, not h squared.',r'D_+u_0=\frac{-3u_0+4u_1-u_2}{2h},\quad D_-u_N=\frac{3u_N-4u_{N-1}+u_{N-2}}{2h}'),
      ('Normal derivative','For outward unit normal n, use its coordinate components. A normal condition is one equation, not two independent component conditions.',r'\frac{\partial u}{\partial n}=n_xu_x+n_yu_y')]:
        equation(o,title,text,latex)

def classify(p):
    o=output();es=[expression(p.get(k,d),(x,y)) for k,d in zip('ABCDEFG',['1','0','1','0','0','0','0'])]
    a,b,c,d,e,f,g=es
    equation(o,'General linear PDE','Coefficients may depend on x and y. Classification is local; y may represent time.',sp.latex(a)+r'u_{xx}+('+sp.latex(b)+r')u_{xy}+('+sp.latex(c)+r')u_{yy}+('+sp.latex(d)+r')u_x+('+sp.latex(e)+r')u_y+('+sp.latex(f)+r')u='+sp.latex(g))
    disc=sp.simplify(b*b-4*a*c)
    equation(o,'Discriminant','Negative: elliptic; zero: parabolic; positive: hyperbolic. If all principal coefficients vanish, it is not a second-order PDE at that point.',r'\Delta=B^2-4AC='+sp.latex(disc))
    rows=[]
    points=p.get('points','0,0')
    for line in points.splitlines():
        if not line.strip():continue
        q=[scalar(s) for s in line.replace(',',' ').split()]
        if len(q)!=2:raise ValueError('Classification points need x,y per line.')
        av,bv,cv=[real(z.subs({x:q[0],y:q[1]})) for z in es[:3]]
        delta=bv*bv-4*av*cv
        scale=max(bv*bv,abs(4*av*cv))
        typ='Degenerate / lower order' if av==bv==cv==0 else ('Parabolic' if abs(delta)<=1e-12*max(scale,1e-300) else 'Elliptic' if delta<0 else 'Hyperbolic')
        rows.append(q+[av,bv,cv,delta,typ])
    if not rows:raise ValueError('Enter at least one classification point.')
    table(o,'Local PDE classification',['x','y','A','B','C','B²-4AC','type'],rows)
    stencils(o)
    if p.get('sample_function','').strip():
        u=expression(p['sample_function'],(x,y));h=scalar(p.get('hx','.1'));k=scalar(p.get('hy','.1'))
        if min(h,k)<=0:raise ValueError('Positive steps required.')
        uf=fn(p['sample_function'])[1];rr=[]
        for r in rows:
            xx,yy=r[:2]
            scheme=p.get('difference','Central')
            if scheme=='Central':
                w1={-1:-.5,1:.5};w2={-1:1,0:-2,1:1}
            elif scheme=='Forward':
                w1={0:-1.5,1:2,2:-.5};w2={0:2,1:-5,2:4,3:-1}
            elif scheme=='Backward':
                w1={0:1.5,-1:-2,-2:.5};w2={0:2,-1:-5,-2:4,-3:-1}
            else:raise ValueError('Choose Central, Forward or Backward differences.')
            approximations=[sum(w*uf(xx+di*h,yy) for di,w in w1.items())/h,
                            sum(w*uf(xx,yy+dj*k) for dj,w in w1.items())/k,
                            sum(w*uf(xx+di*h,yy) for di,w in w2.items())/h**2,
                            sum(w*uf(xx,yy+dj*k) for dj,w in w2.items())/k**2,
                            sum(w*v*uf(xx+di*h,yy+dj*k) for di,w in w1.items() for dj,v in w1.items())/(h*k)]
            for name,z,v in zip(['u_x','u_y','u_xx','u_yy','u_xy'],[sp.diff(u,x),sp.diff(u,y),sp.diff(u,x,2),sp.diff(u,y,2),sp.diff(u,x,y)],approximations):
                exact=real(z.subs({x:xx,y:yy}));rr.append([xx,yy,name,v,exact,v-exact])
        equation(o,'Selected derivative practice scheme',p.get('difference','Central')+' differences: tensor products of the first-derivative weights give the mixed derivative. Each one-dimensional formula is second-order accurate for smooth data.',r'D_{xy}u=\sum_{r,s}w_r^{(x)}w_s^{(y)}u(x+rh_x,y+sh_y)')
        table(o,'Finite differences of supplied function',['x','y','derivative','FD','analytic','FD - analytic'],rr)
    o['charts'].append(dict(title='Central stencil / molecule',kind='stencil',xlabel='i offset',ylabel='j offset',points=[[-1,0],[0,0],[1,0],[0,-1],[0,1],[-1,-1],[-1,1],[1,-1],[1,1]],labels=['W','P','E','S','N','SW','NW','SE','NE'],curves=[]))
    return finish(o)

def sparse_equations(o,A,b,names,title):
    table(o,title+' matrix',['row']+names+['RHS'],[[i+1]+list(map(float,row))+[float(b[i])] for i,row in enumerate(A)])
    equation(o,title,'Full coefficients appear in the matrix table; node order is listed explicitly.',r'A\mathbf{u}=\mathbf{b}')
    if len(b)<=18:
        matrix_equation(o,title+' coefficients','Rows follow the node-order table.',r'A',A)
        matrix_equation(o,title+' right side','Known boundary values have been moved to the right side.',r'\mathbf{b}',b)
    for i,row in enumerate(A):
        terms=[f'({v:.10g})'+names[j] for j,v in enumerate(row) if abs(v)>1e-15]
        equation(o,title+f' row {i+1}',' + '.join(terms)+f' = {b[i]:.10g}', '+'.join(terms)+f'={b[i]:.10g}')

def dweights(key,axis,nodes,h):
    i,j=key
    def q(k):return (i+k,j) if axis==0 else (i,j+k)
    if q(-1) in nodes and q(1) in nodes:return {q(-1):-1/(2*h),q(1):1/(2*h)}
    if q(1) in nodes and q(2) in nodes:return {key:-3/(2*h),q(1):4/(2*h),q(2):-1/(2*h)}
    if q(-1) in nodes and q(-2) in nodes:return {key:3/(2*h),q(-1):-4/(2*h),q(-2):1/(2*h)}
    raise ValueError('Boundary derivative lacks three aligned grid nodes. Refine/change the grid; no unavailable stencil is silently substituted.')

def elliptic(p):
    o=output();xs,h=grid(p.get('xmin','0'),p.get('xmax','1'),p.get('hx','.25'))
    ys,k=grid(p.get('ymin','0'),p.get('ymax','1'),p.get('hy','.25'))
    if len(xs)*len(ys)>625:raise ValueError('Use at most 625 bounding-box nodes for this educational dense-matrix workflow.')
    es,fs=zip(*[fn(p.get(key,default)) for key,default in zip('ABCDEFG',['1','0','1','0','0','0','0'])])
    polygon=p.get('edges','').strip();edges=[]
    if polygon:
        for line in polygon.splitlines():
            v=[s.strip() for s in line.split(';')]
            if len(v)!=7:raise ValueError('Polygon edge: x1;y1;x2;y2;alpha;beta;gamma.')
            a,b,c,d=map(scalar,v[:4]);edges.append(((a,b),(c,d),[fn(z)[1] for z in v[4:]],v[4:]))
        if len(edges)<3:raise ValueError('A polygon needs at least three ordered edges.')
        for n,(a,b,_,_) in enumerate(edges):
            if np.linalg.norm(np.array(b)-a)<1e-12 or not np.allclose(b,edges[(n+1)%len(edges)][0]):raise ValueError('Polygon edges must form a closed counterclockwise chain.')
            for xx,yy in (a,b):
                if not (xs[0]-1e-10<=xx<=xs[-1]+1e-10 and ys[0]-1e-10<=yy<=ys[-1]+1e-10) or abs((xx-xs[0])/h-round((xx-xs[0])/h))>1e-8 or abs((yy-ys[0])/k-round((yy-ys[0])/k))>1e-8:raise ValueError('Polygon vertices must lie on the bounding grid.')
        area=sum(a[0]*b[1]-b[0]*a[1] for a,b,_,_ in edges)
        if area<=0:raise ValueError('Polygon vertices must be counterclockwise.')
        # A convex polygon gives unambiguous inward Cartesian stencils at oblique boundaries.
        for a,b,_,_ in edges:
            if any((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])<-1e-9 for c,_,_,_ in edges):raise ValueError('This workflow supports convex grid-conforming polygons only.')
    else:
        coords=[((xs[0],ys[0]),(xs[-1],ys[0]),'bottom'),((xs[-1],ys[0]),(xs[-1],ys[-1]),'right'),((xs[-1],ys[-1]),(xs[0],ys[-1]),'top'),((xs[0],ys[-1]),(xs[0],ys[0]),'left')]
        for a,b,side in coords:
            ss=[p.get(side+'_'+key,default) for key,default in [('alpha','1'),('beta','0'),('gamma','0')]]
            edges.append((a,b,[fn(z)[1] for z in ss],ss))
    nodes={};membership={}
    for j,yy in enumerate(ys):
        for i,xx in enumerate(xs):
            point=np.array([xx,yy]);which=[];inside=True
            for n,(a,b,_,_) in enumerate(edges):
                ab=np.array(b)-a;cross=ab[0]*(yy-a[1])-ab[1]*(xx-a[0])
                if polygon and cross<-1e-9:inside=False
                if abs(cross)<1e-9 and np.dot(point-a,point-b)<=1e-9:which.append(n)
            if inside:nodes[i,j]=len(nodes);membership[i,j]=which
    if len(nodes)<3:raise ValueError('Empty or undersampled domain.')
    N=len(nodes);M=np.zeros((N,N));rhs=np.zeros(N);known={};coords=[];types=[]
    for key,row in nodes.items():
        i,j=key;xx,yy=xs[i],ys[j];coords.append([float(xx),float(yy)])
        hit=membership[key]
        if hit:
            constraints=[];prescribed=[]
            for en in hit:
                a,b,bfs,ss=edges[en];al,be,ga=[ff(xx,yy) for ff in bfs]
                if al==be==0:raise ValueError('Boundary alpha and beta cannot both be zero.')
                if be==0:prescribed.append(ga/al);continue
                ab=np.array(b)-a;normal=np.array([ab[1],-ab[0]])/np.linalg.norm(ab)
                if not polygon and p.get('boundary_direction','Coordinate')=='Coordinate':normal=abs(normal)
                rr=np.zeros(N);rr[row]=al
                for axis,step in [(0,h),(1,k)]:
                    if abs(normal[axis])>1e-12:
                        for node,w in dweights(key,axis,nodes,step).items():rr[nodes[node]]+=be*normal[axis]*w
                constraints.append((rr,ga))
            if prescribed:
                if max(prescribed)-min(prescribed)>1e-8*max(1,max(map(abs,prescribed))):raise ValueError(f'Conflicting prescribed corner values at ({xx:g},{yy:g}).')
                known[row]=prescribed[0];M[row,row]=1;rhs[row]=prescribed[0];types.append('Dirichlet')
            else:
                M[row]=np.mean([v[0] for v in constraints],axis=0);rhs[row]=np.mean([v[1] for v in constraints]);types.append('Robin/Neumann'+(' averaged corner' if len(hit)>1 else ''))
        else:
            a,b,c,d,e,f,g=[ff(xx,yy) for ff in fs]
            if b*b-4*a*c>=0:raise ValueError(f'Not elliptic at interior node ({xx:g},{yy:g}); use classification or time-dependent workflow.')
            w={(i,j): -2*a/h**2-2*c/k**2+f,(i-1,j):a/h**2-d/(2*h),(i+1,j):a/h**2+d/(2*h),(i,j-1):c/k**2-e/(2*k),(i,j+1):c/k**2+e/(2*k)}
            for di,dj,sgn in [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]:
                if b:w[i+di,j+dj]=b*sgn/(4*h*k)
            for node,val in w.items():
                if val and node not in nodes:raise ValueError('An interior stencil crosses the polygon boundary. This grid is not stencil-conforming; change mesh or geometry.')
                if node in nodes:M[row,nodes[node]]+=val
            rhs[row]=g;types.append('Interior')
    stencils(o)
    equation(o,'Entered steady equation','All coefficient expressions come from your inputs. Derivatives are non-divergence form; expand a flux equation before entering coefficients.', '+'.join('('+sp.latex(z)+')'+suffix for z,suffix in zip(es[:6],[r'u_{xx}',r'u_{xy}',r'u_{yy}',r'u_x',r'u_y',r'u']))+'='+sp.latex(es[6]))
    for en,(a,b,_,ss) in enumerate(edges):
        equation(o,f'Edge {en+1} boundary',f'Edge {a} to {b}. '+('Outward normal derivative.' if polygon or p.get('boundary_direction')=='Outward normal' else 'Increasing coordinate derivative (x on vertical sides, y on horizontal sides).'),
                 '('+sp.latex(expression(ss[0]))+')u+('+sp.latex(expression(ss[1]))+r')D_bu='+sp.latex(expression(ss[2])))
    o['notes'].append('At corners, Dirichlet data take precedence over derivative data. Two derivative/Robin rows are averaged, as a stated corner closure; they are not each imposed independently.')
    free=[r for r in range(N) if r not in known];u=np.zeros(N)
    for r,v in known.items():u[r]=v
    K=M[np.ix_(free,free)];q=(rhs-M@u)[free]
    table(o,'Node order and boundary classification',['node','i','j','x','y','type'],[[r+1,key[0]+1,key[1]+1,*coords[r],types[r]] for key,r in nodes.items()])
    names=[f'u_{{{r+1}}}' for r in free]
    if not free:raise ValueError('There are no unknown grid nodes.')
    sparse_equations(o,K,q,names,'Reduced steady system')
    equation(o,'Partition','Prescribed values are eliminated; unknown order follows free node IDs.',r'K_{FF}u_F=b_F-K_{FD}u_D')
    o['pde_system']=dict(matrix=K.tolist(),rhs=q.tolist(),free_nodes=[r+1 for r in free],coordinates=coords)
    o['charts'].append(dict(title='Spatial grid and node IDs',kind='mesh',points=coords,labels=[str(r+1) for r in range(N)],edges=[[list(a),list(b)] for a,b,_,_ in edges],xlabel='x',ylabel='y',curves=[]))
    if p.get('equations_only'):return finish(o)
    sol,ok=iterative(K,q,p,o,names);u[free]=sol
    table(o,'Steady PDE nodal solution',['node','x','y','u'],[[r+1,*coords[r],float(u[r])] for r in range(N)])
    table(o,'Algebraic checks',['converged','max residual'],[[ok,float(max(abs(K@sol-q)))]])
    br=[]
    for key,row in nodes.items():
        xx,yy=coords[row]
        for en in membership[key]:
            a,b,bfs,_=edges[en];al,be,ga=[ff(xx,yy) for ff in bfs]
            res=al*u[row]-ga
            if be:
                ab=np.array(b)-a;normal=np.array([ab[1],-ab[0]])/np.linalg.norm(ab)
                if not polygon and p.get('boundary_direction','Coordinate')=='Coordinate':normal=abs(normal)
                try:
                    for axis,step in [(0,h),(1,k)]:
                        if abs(normal[axis])>1e-12:res+=be*normal[axis]*sum(w*u[nodes[nd]] for nd,w in dweights(key,axis,nodes,step).items())
                except ValueError:res=None
            br.append([row+1,en+1,real(res) if res is not None else None])
    table(o,'Individual edge residuals (corners may use precedence or averaging)',['node','edge','alpha*u+beta*derivative-gamma'],br)
    values=[[None]*len(xs) for _ in ys]
    deriv=[]
    for key,r in nodes.items():
        values[key[1]][key[0]]=float(u[r])
        try:ux=sum(w*u[nodes[n]] for n,w in dweights(key,0,nodes,h).items())
        except ValueError:ux=None
        try:uy=sum(w*u[nodes[n]] for n,w in dweights(key,1,nodes,k).items())
        except ValueError:uy=None
        deriv.append([r+1,*coords[r],float(ux) if ux is not None else None,float(uy) if uy is not None else None])
    table(o,'Spatial derivatives (unavailable stencils are N/A)',['node','x','y','u_x','u_y'],deriv)
    o['charts'].append(dict(title='Steady PDE field',kind='heatmap',x=xs.tolist(),y=ys.tolist(),z=values,xlabel='x',ylabel='y',curves=[]))
    for j,yy in enumerate(ys):
        ids=[nodes[i,j] for i in range(len(xs)) if (i,j) in nodes]
        if len(ids)>=2:
            xx=[coords[r][0] for r in ids];uu=[float(u[r]) for r in ids]
            o['datasets'].append(dict(label=f'PDE u at y={yy:g}',x=xx,y=uu))
    chosen=scalar(p.get('slice_y',str(ys[-1])))
    j=int(np.argmin(abs(ys-chosen)))
    if abs(ys[j]-chosen)>1e-8:raise ValueError('Requested y slice must be a grid coordinate.')
    ids=[nodes[i,j] for i in range(len(xs)) if (i,j) in nodes]
    if ids:
        o['charts'].append(dict(title=f'Slice at y={chosen:g}',xlabel='x',ylabel='u and u_x',curves=[dict(label='u',x=[coords[r][0] for r in ids],y=[float(u[r]) for r in ids],style='nodes'),dict(label='u_x',x=[coords[r][0] for r in ids if deriv[r][3] is not None],y=[deriv[r][3] for r in ids if deriv[r][3] is not None],style='nodes')]))
    return finish(o)

def derivative_matrices(N,h):
    D=np.zeros((N,N));D2=np.zeros((N,N))
    for i in range(1,N-1):
        D[i,i-1:i+2]=[-1/(2*h),0,1/(2*h)]
        D2[i,i-1:i+2]=[1/h**2,-2/h**2,1/h**2]
    D[0,:3]=np.array([-3,4,-1])/(2*h);D[-1,-3:]=np.array([1,-4,3])/(2*h)
    return D,D2

def principal_amplification(m,a,e,ratio,theta):
    """Frozen, infinite-grid principal symbol of the actual centered recurrence.

    The repeated unit root at zero frequency is excluded from the sampled check.
    This is a necessary diagnostic, not a boundary/variable-coefficient proof.
    """
    phase=np.linspace(0,np.pi,257)[1:]
    s=np.sin(phase);q=4*np.sin(phase/2)**2
    lead=m-.5j*e*ratio*s+(1-theta)*a*ratio**2*q
    middle=2*m-theta*a*ratio**2*q
    previous=-m-.5j*e*ratio*s
    if np.any(abs(lead)<1e-13*max(1,abs(m))):
        raise ValueError('Singular frozen principal amplification polynomial; change the time step or spatial weighting.')
    radical=np.sqrt((middle**2+4*lead*previous).astype(complex))
    amp=np.maximum(abs((middle+radical)/(2*lead)),abs((middle-radical)/(2*lead)))
    k=int(np.argmax(amp))
    return float(amp[k]),float(phase[k])

def transient(p):
    o=output();wave=p.get('mode') in ('Wave','Hyperbolic 1D')
    xs,h=grid(p.get('xmin','0'),p.get('xmax','1'),p.get('hx','.1'))
    ts,dt=grid(p.get('tmin','0'),p.get('tmax','1'),p.get('dt','.01'),1)
    N=len(xs);steps=len(ts)-1
    if N>201 or N*len(ts)>50000:raise ValueError('Use at most 201 spatial nodes and 50000 space-time values.')
    method=p.get('time_method','Explicit');theta=1. if method=='Explicit' else scalar(p.get('theta','.5'))
    if not 0<=theta<=1:raise ValueError('Theta is the OLD-level weight and must be between 0 and 1.')
    reaction=p.get('reaction','Old level')
    if reaction not in ('Old level','Weighted'):raise ValueError('Unknown reaction treatment.')
    rho=theta if reaction=='Weighted' else 1.
    symbolic,funcs=zip(*[fn(p.get(key,default),(x,t)) for key,default in [('m','1'),('d','0' if wave else '1'),('a','1'),('b','0'),('c','0'),('mixed','0'),('source','0')]])
    D,D2=derivative_matrices(N,h);I=np.eye(N)
    boundary=[]
    for side in ('left','right'):
        boundary.append([fn(p.get('time_'+side+'_'+key,default),(x,t)) for key,default in [('alpha','1'),('beta','0'),('gamma','0')]])
    def bc(tt):
        rows=[];data=[]
        for row,ff in zip([0,N-1],boundary):
            al,be,ga=[f(xs[row],tt) for _,f in ff]
            if al==be==0:raise ValueError('Boundary alpha and beta cannot both vanish.')
            rr=be*D[row].copy();rr[row]+=al
            rows.append(rr);data.append(ga)
        return np.array(rows),np.array(data)
    def impose(K,q,tt):
        B,g=bc(tt);K[[0,N-1]]=B;q[[0,N-1]]=g
        return K,q
    def coeff(tt):
        z=np.array([[f(xx,tt) for f in funcs] for xx in xs]).T
        if wave:
            if np.any(z[0]<=0):raise ValueError('Second-order evolution requires m>0 at all grid nodes; normalize the equation if needed.')
            if np.any(z[5]**2+4*z[0]*z[2]<0):
                raise ValueError('Not hyperbolic: mixed^2 + 4*m*a must be nonnegative at all grid nodes.')
        elif np.any(z[1]==0):raise ValueError('Heat mode requires nonzero d at all grid nodes.')
        return z
    order='tt' if wave else 't'
    lhs=('('+sp.latex(symbolic[0])+r')u_{tt}+' if wave else '')+'('+sp.latex(symbolic[1])+r')u_t'
    rhs='+'.join('('+sp.latex(z)+')'+s for z,s in zip(symbolic[2:],[r'u_{xx}',r'u_x',r'u',r'u_{xt}','']))
    equation(o,'Entered evolution equation','Use x for space and t for time, even if the lesson calls time y. Coefficients may depend on x,t. Heat mode ignores m.',lhs+'='+rhs)
    stencils(o)
    equation(o,'Time weighting',f'Theta={theta:g} weights the OLD level; 1-theta weights the NEW level. Reaction: {reaction}. Coefficients and source are evaluated at t_n. This reproduces the stated spatial-weighting convention, not an unconditional stability guarantee for every PDE.',
             rf'\theta={theta:g},\quad L^n=\operatorname{{diag}}(a^n)D_{{xx}}+\operatorname{{diag}}(b^n)D_x')
    if wave:
        equation(o,'Hyperbolic characteristics','Negative a is permitted when the mixed derivative keeps the principal part hyperbolic. Speeds are dx/dt; t may represent a spatial marching coordinate.',
                 r'\Delta=e^2+4ma\geq0,\qquad c_{\pm}=\frac{-e\pm\sqrt{e^2+4ma}}{2m}')
        equation(o,'Frozen principal amplification check','For each sampled coefficient triple, sample 256 nonzero Fourier phases through pi. A root modulus above one detects growth in the principal centered scheme. Lower-order terms, boundaries and variable coefficients are not certified by this test.',
                 r'[m-\mathrm{i}er\sin\xi/2+4(1-\theta)ar^2\sin^2(\xi/2)]z^2-[2m-4\theta ar^2\sin^2(\xi/2)]z+m+\mathrm{i}er\sin\xi/2=0,\quad r=\Delta t/h')
        equation(o,'Wave time derivatives','Central time differences; mixed derivative uses D_x applied to the central time derivative.',
                 r'u_{tt}^n\simeq\frac{u^{n+1}-2u^n+u^{n-1}}{\Delta t^2},\quad u_t^n\simeq\frac{u^{n+1}-u^{n-1}}{2\Delta t}')
        if symbolic[5]!=0:
            equation(o,'Mixed space-time stencil','Central difference in both coordinates. The mixed derivative is evaluated at level n; it is not additionally averaged at n and n+1. This agrees with the central mixed stencil in Unit III-A, slide 9. Spatial weighting and initial ghost elimination follow Unit III-B, slides 19 and 28-31; those slides do not work a mixed implicit example.',
                     r'u_{xt,i}^n\simeq\frac{u_{i+1}^{n+1}-u_{i-1}^{n+1}-u_{i+1}^{n-1}+u_{i-1}^{n-1}}{4h\Delta t}')
        equation(o,'Wave recurrence','M=diag(m), H=diag(d), E=diag(mixed), C=diag(c). All are evaluated at t_n.',
                 r'[M/\Delta t^2+H/(2\Delta t)-ED_x/(2\Delta t)-(1-\theta)L-(1-\rho)C]u^{n+1}=[2M/\Delta t^2+\theta L+\rho C]u^n+[-M/\Delta t^2+H/(2\Delta t)-ED_x/(2\Delta t)]u^{n-1}+f^n')
        equation(o,'Wave initial velocity and ghost elimination','Eliminate the fictitious previous level using the initial velocity v0. Substitution produces the first-step matrix, including the factor 2 on the mass term.',
                 r'u^{-1}=u^1-2\Delta t\,v^0')
    else:
        equation(o,'Heat time derivative and mixed term','Forward difference in time; spatial first/second derivatives are central in the interior.',
                 r'u_t^n\simeq\frac{u^{n+1}-u^n}{\Delta t},\quad u_{xt}^n\simeq D_x\frac{u^{n+1}-u^n}{\Delta t}')
        equation(o,'Heat matrix recurrence','H=diag(d), E=diag(mixed), C=diag(c). Mixed u_xt produces a coupled mass matrix even when the spatial method is Explicit.',
                 r'[H/\Delta t-ED_x/\Delta t-(1-\theta)L-(1-\rho)C]u^{n+1}=[H/\Delta t-ED_x/\Delta t+\theta L+\rho C]u^n+f^n')
    equation(o,'Reaction weight', 'rho=1 uses the old level; rho=theta weights the reaction in the same way as the spatial derivatives.',rf'\rho={rho:g}')
    for side,ff in zip(('Left','Right'),boundary):
        equation(o,side+' boundary','The derivative is in increasing x at both ends. Boundary conditions are imposed at each new time level.',
                 '('+sp.latex(ff[0][0])+')u+('+sp.latex(ff[1][0])+r')u_x='+sp.latex(ff[2][0]))
    initial_mode=p.get('initial_mode','Function')
    if initial_mode=='Relation' and wave:raise ValueError('Wave mode needs both initial displacement and initial velocity functions.')
    if initial_mode=='Relation':
        z=coeff(ts[0]);m,d,a,b,c,e,f=z
        if np.any(e):raise ValueError('Initial alpha*u+beta*u_t relation currently requires zero mixed u_xt coefficient.')
        aa=fn(p.get('ic_alpha','1'),(x,))[1];bb=fn(p.get('ic_beta','0'),(x,))[1];gg=fn(p.get('ic_gamma','0'),(x,))[1]
        al=np.array([aa(xx) for xx in xs]);be=np.array([bb(xx) for xx in xs]);ga=np.array([gg(xx) for xx in xs])
        L=a[:,None]*D2+b[:,None]*D+np.diag(c)
        K=np.diag(al)+(be/d)[:,None]*L;q=ga-be/d*f
        impose(K,q,ts[0])
        equation(o,'Initial relation converted to a spatial system','Substitute the PDE for u_t, then impose the spatial boundary conditions at the initial time.',
                 r'[\operatorname{diag}(\alpha)+\operatorname{diag}(\beta/d)(L+C)]u^0=\gamma-(\beta/d)f^0')
        sparse_equations(o,K,q,[f'u_{{{i+1}}}^0' for i in range(N)],'Initial-condition system')
        try:u0=np.linalg.solve(K,q)
        except np.linalg.LinAlgError as err:raise ValueError('Initial relation does not determine a unique initial grid.') from err
    else:
        e0,f0=fn(p.get('ic','0'),(x,));u0=np.array([f0(xx) for xx in xs])
        equation(o,'Initial displacement / temperature','Values at t0 are taken from this function, including endpoints.',r'u(x,t_0)='+sp.latex(e0))
    ev,fv=fn(p.get('velocity','0'),(x,));v0=np.array([fv(xx) for xx in xs]) if wave else np.zeros(N)
    if wave:equation(o,'Initial velocity','Required independently of the initial displacement.',r'u_t(x,t_0)='+sp.latex(ev))
    B,g=bc(ts[0]);mismatch=B@u0-g
    table(o,'Initial boundary compatibility',['side','discrete boundary residual'],[['left',float(mismatch[0])],['right',float(mismatch[1])]])
    if max(abs(mismatch))>1e-8:
        if p.get('compatibility','Keep initial data')=='Require compatibility':raise ValueError('Initial data and discrete boundary conditions disagree at t0.')
        o['warnings'].append('Initial data and boundary data disagree at t0. Initial endpoint values are retained; boundary conditions apply for t>t0. This may reduce smoothness/accuracy.')
    if wave:
        # Time-differentiated boundary compatibility is informative, not silently enforced.
        vr=[]
        for row,ff in zip([0,N-1],boundary):
            al,be,ga=[ee for ee,_ in ff]
            rr=real((al*v0[row]+be*(D[row]@v0)+sp.diff(al,t)*u0[row]+sp.diff(be,t)*(D[row]@u0)-sp.diff(ga,t)).subs({x:xs[row],t:ts[0]}))
            vr.append(rr)
        table(o,'Initial velocity boundary compatibility',['side','time-differentiated boundary residual'],[['left',vr[0]],['right',vr[1]]])
        if max(abs(np.array(vr)))>1e-8:
            if p.get('compatibility','Keep initial data')=='Require compatibility':raise ValueError('Initial velocity is incompatible with the time-differentiated boundary data at t0.')
            o['warnings'].append('Initial velocity is incompatible with the time-differentiated boundary data at t0. The specified initial velocity is retained.')
    report_step=int(scalar(p.get('report_step','1')))
    if not 1<=report_step<=steps:raise ValueError('Worked time-step index must be between 1 and the number of time steps.')
    if p.get('equations_only') and report_step>1:
        raise ValueError('Equation preview supports step 1. To inspect a later step, solve with that Worked step index.')
    states=[u0];summary=[];ratios=[];warned=False
    characteristic_rows=[];amplification_rows=[];symbol_cache={};diagnostic_messages=set()
    def diagnostic(message):
        if p.get('stability','Reject unsafe')=='Reject unsafe':raise ValueError(message+' Select Warn and run only for a documented formal discretization study.')
        if message not in diagnostic_messages:o['warnings'].append(message);diagnostic_messages.add(message)
    # Check both the input and final grid levels, not only levels used for forcing.
    coeff(ts[-1])
    for n,tt in enumerate(ts[:-1]):
        m,d,a,b,c,e,f=coeff(tt);M=np.diag(m);H=np.diag(d);E=e[:,None]*D;C=np.diag(c);L=a[:,None]*D2+b[:,None]*D
        if wave:
            disc=e*e+4*m*a
            cm=(-e-np.sqrt(disc))/(2*m);cp=(-e+np.sqrt(disc))/(2*m)
            ratio=float(max(np.maximum(abs(cm),abs(cp)))*dt/h);threshold=1.
            characteristic_rows.append([n,float(tt),float(min(disc)),float(min(cm)),float(max(cp)),int(cm[0]>0)+int(cp[0]>0),int(cm[-1]<0)+int(cp[-1]<0),ratio])
            if np.any(disc==0):diagnostic('Degenerate repeated characteristic detected; strict hyperbolicity and strong well-posedness are not established.')
            if not (cm[0]<0<cp[0] and cm[-1]<0<cp[-1]):
                diagnostic('Endpoint characteristic counts do not match the usual one-incoming-field-per-end setup. This interface imposes one scalar boundary equation at each end; the continuous initial-boundary problem is not certified as well posed.')
            if np.any(e) or np.any(a<0) or p.get('mode')=='Hyperbolic 1D':
                diagnostics=[]
                for mi,ai,ei in zip(m,a,e):
                    key=(float(mi),float(ai),float(ei),dt/h,theta)
                    if key not in symbol_cache:symbol_cache[key]=principal_amplification(*key)
                    diagnostics.append(symbol_cache[key])
                amp,phase=max(diagnostics,key=lambda z:z[0])
                amplification_rows.append([n,float(tt),amp,phase,amp<=1+1e-7])
                if amp>1+1e-7:diagnostic('Frozen principal Fourier check detects amplification greater than one in this centered scheme. A small algebraic residual does not establish PDE accuracy or stability; reducing the step alone may not fix negative-a grid modes.')
        else:
            ratio=float(max(a/d*dt/h**2));threshold=.5
        ratios.append(ratio)
        if method=='Explicit' and not np.any(e):
            unsafe=ratio>threshold+1e-12 or (not wave and np.any(a/d<0))
            if unsafe:
                message=f'Basic explicit {"wave CFL" if wave else "diffusion"} limit fails: ratio {ratio:.6g}, limit {threshold:g}.'
                if p.get('stability','Reject unsafe')=='Reject unsafe':raise ValueError(message+' Reduce dt or explicitly choose Warn and run.')
                if not warned:o['warnings'].append(message);warned=True
        u=states[-1]
        if wave:
            prev=states[-2] if n else None
            K=M/dt**2+H/(2*dt)-E/(2*dt)-(1-theta)*L-(1-rho)*C
            R=-M/dt**2+H/(2*dt)-E/(2*dt)
            q=(2*M/dt**2+theta*L+rho*C)@u+f
            if n:q+=R@prev
            else:
                K=K-R;q-=2*dt*(R@v0)
        else:
            mass=H/dt-E/dt
            K=mass-(1-theta)*L-(1-rho)*C
            q=(mass+theta*L+rho*C)@u+f
        impose(K,q,ts[n+1])
        prescribed={}
        for row,ff in zip([0,N-1],boundary):
            al,be,ga=[fun(xs[row],ts[n+1]) for _,fun in ff]
            if be==0:prescribed[row]=ga/al
        free=[i for i in range(N) if i not in prescribed];known=np.zeros(N)
        for i,val in prescribed.items():known[i]=val
        A=K[np.ix_(free,free)];rhs=(q-K@known)[free]
        if n+1==report_step:
            sparse_equations(o,A,rhs,[f'u_{{{i+1}}}^{{{n+1}}}' for i in free],f'Time step {n+1}')
            o['pde_system']=dict(matrix=A.tolist(),rhs=rhs.tolist(),free_nodes=[i+1 for i in free],time=float(ts[n+1]))
            equation(o,'Time-step partition','Prescribed endpoint values at the NEW time are eliminated before solving.',r'A_{FF}u_F^{n+1}=b_F-A_{FD}u_D^{n+1}')
        if p.get('equations_only'):return finish(o)
        # Iterative solving is optional and logs the selected step; other step histories are summarized.
        tmp=o if n+1==report_step else output()
        pp=dict(p,initial=p.get('initial',''))
        if pp.get('solver','Direct')=='Direct':
            try:v=np.linalg.solve(A,rhs)
            except np.linalg.LinAlgError as err:raise ValueError(f'Singular time-step matrix at step {n+1}.') from err
            ok=True
        else:v,ok=iterative(A,rhs,pp,tmp,[f'u_{{{i+1}}}' for i in free])
        if not ok:raise ValueError(f'Linear iteration failed at time step {n+1}; no later states are reported.')
        new=known;new[free]=v
        if not np.all(np.isfinite(new)) or max(abs(new))>1e100:raise ValueError('Time integration diverged or overflowed. Revisit PDE, boundary data and stability.')
        summary.append([n+1,float(ts[n+1]),float(min(new)),float(max(new)),float(max(abs(K@new-q))),ratio])
        states.append(new)
    U=np.asarray(states)
    if wave:
        table(o,'Hyperbolic characteristics',['old step','t','min discriminant','min c_minus','max c_plus','incoming at left','incoming at right','max characteristic Courant'],characteristic_rows)
        if amplification_rows:table(o,'Frozen principal amplification',['old step','t','max root modulus','phase radians','sampled modulus <= 1'],amplification_rows)
    table(o,'Time-step checks',['step','t','min u','max u','max algebraic residual','diffusion ratio / characteristic Courant'],summary)
    table(o,'Space-time solution',['step','t']+[f'x={xx:.10g}' for xx in xs],[[n,float(tt)]+[float(v) for v in U[n]] for n,tt in enumerate(ts)])
    slopes=U@D.T
    table(o,'Space-time first spatial derivative',['step','t']+[f'x={xx:.10g}' for xx in xs],[[n,float(tt)]+[float(v) for v in slopes[n]] for n,tt in enumerate(ts)])
    final_rows=[[i+1,float(xx),float(U[-1,i]),float(slopes[-1,i])] for i,xx in enumerate(xs)]
    table(o,'Final spatial slice',['node','x','u','u_x'],final_rows)
    if p.get('exact','').strip():
        exact=fn(p['exact'],(x,t))[1];errors=[]
        for n,tt in enumerate(ts):
            for i,xx in enumerate(xs):
                ref=exact(xx,tt);err=ref-U[n,i]
                errors.append([float(xx),float(tt),float(U[n,i]),ref,float(err),float(err/ref*100) if ref else None])
        table(o,'Supplied exact reference comparison',['x','t','numerical','reference','reference - numerical','signed error %'],errors)
    select=sorted(set([0,steps//2,steps]))
    o['charts'].append(dict(title='Time evolution: spatial slices',xlabel='x',ylabel='u',curves=[dict(label=f't={ts[n]:g}',x=xs.tolist(),y=U[n].tolist(),style='nodes') for n in select]))
    o['charts'].append(dict(title=f'Final u and u_x at t={ts[-1]:g}',xlabel='x',ylabel='u and u_x',curves=[dict(label='u',x=xs.tolist(),y=U[-1].tolist(),style='nodes'),dict(label='u_x',x=xs.tolist(),y=slopes[-1].tolist(),style='nodes')]))
    o['charts'].append(dict(title='Space-time field',kind='heatmap',x=xs.tolist(),y=ts.tolist(),z=U.tolist(),xlabel='x',ylabel='t',curves=[]))
    # Draw all nodes for small meshes; readable sampled time rows for large histories.
    chosen=sorted(set(np.linspace(0,steps,min(steps+1,20)).astype(int)))
    o['charts'].append(dict(title='Space-time grid (sampled rows if large)',kind='mesh',points=[[float(xx),float(ts[n])] for n in chosen for xx in xs],labels=[],edges=[],xlabel='x',ylabel='t',curves=[]))
    o['charts'].append(dict(title='Time stencil / molecule',kind='stencil',points=[[-1,0],[0,0],[1,0],[0,1]]+([[0,-1]] if wave else [])+([[-1,1],[1,1]] if theta!=1 else []),labels=['W old','P old','E old','P new']+(['P previous'] if wave else [])+(['W new','E new'] if theta!=1 else []),xlabel='space index offset',ylabel='time index offset',curves=[]))
    if expression(p.get('mixed','0'),(x,t))!=0:
        stencil=o['charts'][-1]
        extra=[([-1,1],'W new'),([1,1],'E new')]
        if wave:extra += [([-1,-1],'W previous'),([1,-1],'E previous')]
        for point,label in extra:
            if point not in stencil['points']:stencil['points'].append(point);stencil['labels'].append(label)
    for n in range(len(ts)):
        o['datasets'].append(dict(label=f'PDE u at t={ts[n]:g}',x=xs.tolist(),y=U[n].tolist()))
    o['pde_grid']=dict(x=xs.tolist(),t=ts.tolist(),u=U.tolist())
    o['notes'].append(f'Maximum {"characteristic Courant number" if wave else "diffusion ratio"} = {max(ratios):.10g}. For mixed hyperbolic equations the Courant number is descriptive, not the stability threshold of this coupled scheme. Consult the frozen principal amplification table; boundaries and variable/lower-order coefficients require additional analysis.')
    if any(expression(p.get(z,'0'),(x,t))!=0 for z in ('b','c','mixed')):o['warnings'].append('Advection, reaction, or mixed derivatives are present. The displayed diffusion/CFL check alone is not a stability guarantee.')
    if method!='Explicit':o['notes'].append('Implicit is not automatically unconditionally stable: old-level weight, explicit reaction, variable coefficients, and mixed terms matter. Standard diffusion theta stability requires new-level weight >= 1/2.')
    return finish(o)

def calculate(p):
    import copy
    mode=p.get('mode','Classify / stencils')
    if mode=='Classify / stencils':result=classify(p)
    elif mode=='Elliptic 2D':result=elliptic(p)
    elif mode in ('Heat','Wave','Hyperbolic 1D'):result=transient(p)
    else:raise ValueError('Choose a PDE workflow.')
    # Freeze solve-time inputs for post-processing; old saved files are not migrated.
    result['pde_inputs']=copy.deepcopy(p)
    return result
