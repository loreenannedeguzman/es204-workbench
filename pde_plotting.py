"""Serialized PDE grid and field plots, also supported by saved sessions."""
import numpy as np

def draw_pde(ax,c):
    kind=c['kind']
    if kind=='heatmap':
        z=np.array([[np.nan if v is None else v for v in row] for row in c['z']])
        im=ax.pcolormesh(c['x'],c['y'],np.ma.masked_invalid(z),shading='nearest',cmap='viridis')
        ax.figure.colorbar(im,ax=ax,label='u')
        ax.set_xlim(c['x'][0],c['x'][-1]);ax.set_ylim(c['y'][0],c['y'][-1])
    else:
        q=np.asarray(c['points'])
        if len(q):
            ax.scatter(q[:,0],q[:,1],s=18,c='#176c8c',zorder=3)
            if kind=='mesh':
                for a in np.unique(q[:,0]):
                    line=q[q[:,0]==a];line=line[np.argsort(line[:,1])]
                    ax.plot(line[:,0],line[:,1],color='gray',alpha=.3,linewidth=.7)
                for b in np.unique(q[:,1]):
                    line=q[q[:,1]==b];line=line[np.argsort(line[:,0])]
                    ax.plot(line[:,0],line[:,1],color='gray',alpha=.3,linewidth=.7)
            for (xx,yy),label in zip(q,c.get('labels',[])):
                if len(q)<=100:ax.annotate(label,(xx,yy),xytext=(4,4),textcoords='offset points',fontsize=8)
        for edge in c.get('edges',[]):
            ax.plot([v[0] for v in edge],[v[1] for v in edge],color='black',linewidth=1.5)
        ax.margins(.12)
        ax.grid(True,alpha=.2)
    ax.set(title=c['title'],xlabel=c.get('xlabel','x'),ylabel=c.get('ylabel','y'))
    if kind=='stencil':ax.set_aspect('equal',adjustable='box')
    return ax
