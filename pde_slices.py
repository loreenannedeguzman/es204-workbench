"""Read-only PDE post-processing. No solver calls; no mutation of source inputs/results."""
import copy
import hashlib
import json
import math
import re
import numpy as np
import sympy as sp
from pde_methods import expression, scalar, fn, x, y, t

POLICIES=['Reconstructed only','Use boundary data where determined','Compare both']

def digest(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,allow_nan=False,separators=(',',':')).encode()).hexdigest()

def source(result, inputs=None, label='Current PDE result'):
    if not isinstance(result,dict) or not result.get('pde'):
        raise ValueError('Select a computed PDE result or load a saved PDE session.')
    frozen=result.get('pde_inputs')
    candidate=frozen if frozen is not None else (inputs or {})
    if any(k.startswith('pde_') for k in candidate):
        candidate={k[4:]:v for k,v in candidate.items() if k.startswith('pde_')}
    # Copy once: subsequent edits in the main window cannot change this source.
    return dict(result=copy.deepcopy(result),inputs=copy.deepcopy(candidate),label=label,
                fingerprint=digest(result),frozen=frozen is not None)

def from_session(data,label='Saved PDE session'):
    if data.get('session_version')!=1:raise ValueError('Not a supported workbench session.')
    return source(data.get('result'),data.get('inputs',{}),label)

def geometry(s):
    r=s['result']
    if 'pde_grid' in r:
        g=r['pde_grid'];xx=np.asarray(g['x'],float);tt=np.asarray(g['t'],float);uu=np.asarray(g['u'],float)
        if uu.shape!=(len(tt),len(xx)) or not np.all(np.isfinite(uu)):raise ValueError('Invalid stored space-time grid.')
        coords=[(float(a),float(b)) for b in tt for a in xx]
        return 'transient',coords,uu.ravel().tolist(),xx,tt
    tab=next((v for v in r.get('tables',[]) if v['title']=='Steady PDE nodal solution'),None)
    if tab is None:raise ValueError('This result has no solved PDE nodal values. Assemble-only and classification results cannot produce solution slices.')
    cols=tab['columns'];ix,iy,iu=[cols.index(k) for k in ('x','y','u')]
    coords=[(float(v[ix]),float(v[iy])) for v in tab['rows']]
    values=[float(v[iu]) for v in tab['rows']]
    if not np.all(np.isfinite(values)):raise ValueError('Nonfinite source solution.')
    return 'steady',coords,values,np.unique([v[0] for v in coords]),np.unique([v[1] for v in coords])

def boundary_descriptors(s,kind,xx,second):
    """Verify legacy BC settings against the equations saved with the actual result."""
    p=s['inputs'];equations={q['title']:q for q in s['result'].get('equations',[])}
    if not p:return [],'Boundary settings unavailable; reconstruction remains available.'
    descriptors=[]
    def latex_bc(ss,derivative):
        return '('+sp.latex(expression(ss[0]))+')u+('+sp.latex(expression(ss[1]))+')'+derivative+'='+sp.latex(expression(ss[2]))
    if kind=='steady':
        poly=p.get('edges','').strip()
        if poly:
            for line in poly.splitlines():
                if not line.strip():continue
                pieces=[v.strip() for v in line.split(';')]
                if len(pieces)!=7:return [],'Saved polygon settings cannot be verified.'
                a=tuple(map(scalar,pieces[:2]));b=tuple(map(scalar,pieces[2:4]));ss=pieces[4:]
                ab=np.array(b)-a;normal=np.array([ab[1],-ab[0]])/np.linalg.norm(ab)
                descriptors.append(dict(a=a,b=b,normal=normal.tolist(),ss=ss))
        else:
            # Validate domain from inputs as well as equations, not from the requested slice.
            a,b,c,d=[scalar(p.get(k,str(v))) for k,v in [('xmin',xx[0]),('xmax',xx[-1]),('ymin',second[0]),('ymax',second[-1])]]
            for aa,bb,side in [((a,c),(b,c),'bottom'),((b,c),(b,d),'right'),((b,d),(a,d),'top'),((a,d),(a,c),'left')]:
                ss=[p.get(side+'_'+key,default) for key,default in [('alpha','1'),('beta','0'),('gamma','0')]]
                ab=np.array(bb)-aa;normal=np.array([ab[1],-ab[0]])/np.linalg.norm(ab)
                if p.get('boundary_direction','Coordinate')=='Coordinate':normal=abs(normal)
                descriptors.append(dict(a=aa,b=bb,normal=normal.tolist(),ss=ss))
        for i,bd in enumerate(descriptors):
            bd['id']=str(i+1)
            eq=equations.get(f'Edge {i+1} boundary')
            expected_text=f"Edge {bd['a']} to {bd['b']}. "+('Outward normal derivative.' if poly or p.get('boundary_direction')=='Outward normal' else 'Increasing coordinate derivative (x on vertical sides, y on horizontal sides).')
            if eq is None or eq.get('latex')!=latex_bc(bd['ss'],r'D_bu') or re.sub(r'np\.float64\(([^)]*)\)',r'\1',eq.get('text',''))!=expected_text:
                return [],'Boundary settings do not match the equations saved with this result. Load its original session or solve again to attach a verified snapshot; reconstruction is still available.'
            bd['funcs']=[fn(z,(x,y))[1] for z in bd['ss']]
    else:
        for side,loc in [('Left',xx[0]),('Right',xx[-1])]:
            ss=[p.get('time_'+side.lower()+'_'+key,default) for key,default in [('alpha','1'),('beta','0'),('gamma','0')]]
            eq=equations.get(side+' boundary')
            if eq is None or eq.get('latex')!=latex_bc(ss,r'u_x'):
                return [],'Boundary settings do not match the saved evolution equations; reconstruction remains available.'
            descriptors.append(dict(id=side.lower(),loc=float(loc),normal=[1.,0.],ss=ss,funcs=[fn(z,(x,t))[1] for z in ss]))
    provenance='Frozen solve-time settings' if s['frozen'] else 'Legacy settings verified against saved boundary equations'
    return descriptors,provenance

def reconstruct(coords,values,point,axis,axes,lookup=None):
    hvals=np.diff(axes[axis])
    if not len(hvals):return None,'Unavailable stencil'
    h=float(min(hvals))
    if h<=0:return None,'Unavailable stencil'
    def value(offset):
        if lookup is not None:
            mapping,steps,origins=lookup
            key=[int(round((point[d]-origins[d])/steps[d])) for d in (0,1)]
            key[axis]+=offset
            return mapping.get(tuple(key))
        target=list(point);target[axis]+=offset*h
        found=[i for i,q in enumerate(coords) if np.allclose(q,target,rtol=0,atol=h*1e-7)]
        return values[found[0]] if len(found)==1 else None
    um,u0,up=value(-1),value(0),value(1)
    if um is not None and up is not None:return (up-um)/(2*h),'Central difference'
    upp=value(2)
    if up is not None and upp is not None:return (-3*u0+4*up-upp)/(2*h),'Forward second-order difference'
    umm=value(-2)
    if um is not None and umm is not None:return (3*u0-4*um+umm)/(2*h),'Backward second-order difference'
    return None,'Unavailable stencil'

def candidates(descriptors,kind,point,u,quantity):
    matching=[]
    for bd in descriptors:
        if kind=='transient':on=math.isclose(point[0],bd['loc'],rel_tol=0,abs_tol=1e-9)
        else:
            a=np.array(bd['a']);b=np.array(bd['b']);v=np.array(point)
            ab=b-a;vv=v-a
            on=abs(ab[0]*vv[1]-ab[1]*vv[0])<=1e-9*max(1,np.linalg.norm(ab)) and np.dot(v-a,v-b)<=1e-9
        if on:matching.append(bd)
    dirichlet=[];rows=[];rhs=[];ids=[];robin=False
    for bd in matching:
        al,be,ga=[f(*point) for f in bd['funcs']]
        if al==be==0:continue
        if be==0:dirichlet.append((ga/al,bd['id']))
        else:
            rows.append(bd['normal']);rhs.append((ga-al*u)/be);ids.append(bd['id']);robin|=al!=0
    notes=[]
    if len(matching)>1:notes.append('Corner with multiple boundary conditions.')
    if quantity=='u':
        if not dirichlet:return None,'No prescribed u',notes,False
        vals=[v for v,_ in dirichlet]
        if not np.allclose(vals,vals[0],rtol=1e-8,atol=1e-9):
            return None,'Conflicting prescribed values',notes,True
        return vals[0],'Prescribed u; edge '+','.join(i for _,i in dirichlet),notes,False
    if not rows:return None,'No derivative boundary condition',notes,False
    A=np.asarray(rows,float);b=np.asarray(rhs,float)
    gradient=np.linalg.lstsq(A,b,rcond=None)[0]
    axis=0 if quantity=='u_x' else 1
    # Only constraints determining the requested component may replace its FD estimate.
    target=np.eye(2)[axis]
    projection=A.T@np.linalg.lstsq(A.T,target,rcond=None)[0]
    determined=np.allclose(projection,target,atol=1e-9,rtol=1e-9)
    consistent=np.allclose(A@gradient,b,atol=1e-8,rtol=1e-8)
    if not consistent:return None,'Conflicting derivative boundary constraints; edges '+','.join(ids),notes,True
    if not determined:
        notes.append('Normal derivative alone does not determine the requested coordinate component.')
        return None,'Underdetermined boundary component',notes,False
    if dirichlet:
        notes.append('Dirichlet/derivative corner: boundary choice overrides the reconstructed slope only; the original solver used Dirichlet precedence.')
    label=('Robin-derived using stored u' if robin else 'Prescribed derivative')+'; edge '+','.join(ids)
    return float(gradient[axis])+0.0,label,notes,False

def derive(s,fixed='y',location='0',quantity='u_x',policy='Reconstructed only'):
    if policy not in POLICIES:raise ValueError('Unknown boundary-value policy.')
    kind,coords,values,xx,yy=geometry(s)
    allowed=('x','t') if kind=='transient' else ('x','y')
    if fixed not in allowed:raise ValueError('Use fixed '+', '.join(allowed)+' for this source.')
    if quantity not in ('u','u_x','u_y'):raise ValueError('Choose u, u_x or u_y.')
    if kind=='transient' and quantity=='u_y':raise ValueError('Evolution uses x,t: u_y is unavailable. Choose u or u_x.')
    loc=scalar(location);axis=0 if fixed=='x' else 1;vary='x' if axis==1 else allowed[1]
    selected=[(q,v) for q,v in zip(coords,values) if math.isclose(q[axis],loc,abs_tol=1e-9,rel_tol=0)]
    selected.sort(key=lambda q:q[0][1-axis])
    if not selected:raise ValueError('The slice must coincide with a stored grid coordinate; no interpolation is performed.')
    bd,provenance=boundary_descriptors(s,kind,xx,yy)
    if policy!='Reconstructed only' and not bd:raise ValueError(provenance)
    axes=(xx,yy)
    steps=[float(min(np.diff(a))) if len(a)>1 else 1. for a in axes]
    origins=[float(a[0]) for a in axes]
    mapping={tuple(int(round((q[d]-origins[d])/steps[d])) for d in (0,1)):v for q,v in zip(coords,values)}
    lookup=(mapping,steps,origins)
    rows=[];warnings=[]
    if not bd:warnings.append(provenance)
    for point,u in selected:
        reconstructed,method=(u,'Stored nodal value') if quantity=='u' else reconstruct(coords,values,point,0 if quantity=='u_x' else 1,(xx,yy),lookup)
        boundary,bsource,notes,conflict=candidates(bd,kind,point,u,quantity)
        if kind=='transient' and math.isclose(point[1],yy[0],abs_tol=1e-9) and boundary is not None:
            notes.append('Initial-time endpoint: the stored solver may retain initial data rather than enforce boundary data at this instant.')
        used=reconstructed;origin=method
        if policy!='Reconstructed only':
            if conflict:used=None;origin='N/A: conflicting boundary constraints'
            elif boundary is not None:used=boundary;origin=bsource
            else:notes.append(bsource+'; retained nodal reconstruction.')
        elif conflict:notes.append(bsource+'; retained reconstruction by explicit policy.')
        if reconstructed is not None and boundary is not None and not np.isclose(reconstructed,boundary,atol=1e-8,rtol=1e-8):
            notes.append('Boundary value differs from reconstructed value; both are retained in this table.')
        if conflict:warnings.append('Conflicting boundary constraints at '+str(point)+'; no boundary value was chosen.')
        if any('corner:' in n for n in notes):warnings.append('Corner convention is explicit: selected boundary derivatives need not equal slopes reconstructed from the stored solution.')
        delta=None if reconstructed is None or boundary is None else boundary-reconstructed
        rows.append([*point,used,reconstructed,boundary,delta,origin,' '.join(notes)])
    title=f'{quantity} along {fixed}={loc:g}'
    coords_column='t' if kind=='transient' else 'y'
    columns=['x',coords_column,quantity,'reconstructed '+quantity,'boundary '+quantity,'boundary - reconstructed','source','notes']
    xp=[v[1-axis] for v in rows]
    selected_values=[v[2] for v in rows]
    curves=[dict(label=quantity+' (selected)',x=xp,y=selected_values,style='nodes')]
    if policy=='Compare both':curves.append(dict(label=quantity+' (reconstructed)',x=xp,y=[v[3] for v in rows],style='nodes'))
    source_markers=[dict(x=v[1-axis],y=v[2],kind=('boundary' if v[2] is not None and v[4] is not None and policy!='Reconstructed only' else 'reconstructed')) for v in rows]
    caption=('Values reconstructed from the stored nodal solution.' if policy=='Reconstructed only' else 'Boundary data used where the requested quantity is uniquely determined; otherwise nodal reconstruction. Conflicting boundary constraints are N/A.')
    caption+=' Lines connect tabulated points; no fit or interpolation is applied.'
    return dict(slice_version=1,title=title,source_label=s['label'],source_fingerprint=s['fingerprint'],
                boundary_provenance=provenance,settings=dict(fixed=fixed,location=loc,quantity=quantity,policy=policy),
                table=dict(title=title,columns=columns,rows=rows),
                chart=dict(title=title,xlabel=vary,ylabel=quantity,curves=curves,kind='pde_slice',markers=source_markers),
                caption=caption,warnings=list(dict.fromkeys(warnings)))

def draw_slice(ax,chart):
    # NaN retains a gap at unavailable points instead of bridging across them.
    for i,c in enumerate(chart['curves']):
        ax.plot(c['x'],[np.nan if v is None else v for v in c['y']],'-' if i==0 else '--',label=c['label'],color='#155e75' if i==0 else '#888888')
    for kind,marker,color in [('reconstructed','o','#155e75'),('boundary','s','#d97706')]:
        pts=[m for m in chart['markers'] if m['kind']==kind and m['y'] is not None]
        if pts:ax.scatter([p['x'] for p in pts],[p['y'] for p in pts],marker=marker,color=color,label=kind+' value',zorder=3)
    ax.set(title=chart['title'],xlabel=chart['xlabel'],ylabel='$'+chart['ylabel']+'$')
    ax.grid(True,alpha=.3);ax.legend(fontsize=8)
    return ax
