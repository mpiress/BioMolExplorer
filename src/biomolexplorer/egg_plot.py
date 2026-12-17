"""Shared EGG geometry and publication/export presentation.

Two sets of regions can be drawn, and which one appears is never guessed: a
view states its ``barrier_model``.

``local`` draws BioMolExplorer's own legacy approximation -- axis-aligned
ellipses that are not the published SwissADME classifier, and must not be
described as a validated BOILED-Egg.

``boiled_egg`` draws the contours published by Daina and Zoete (2016), which
are rotated, taken from :mod:`biomolexplorer.boiled_egg`, and traced from the
same foci the classifier tests, so a point is never drawn on the far side of
its own class. The legend names the descriptor source as well, because the
descriptors are not the ones the contours were trained on.
"""
import io
import math

REGIONS=((75,2,75,3,'#FFFFFF'),(42,2.3,47,2.2,'#FFE39A'))
PUBLISHED_FILL={'HIA':'#FFFFFF','BBB':'#FFE39A'}
COLORS={'BBB+':'#D55E00','BBB-':'#0072B2','unknown':'#64748B'}
REGION_LABELS={
 'local':('HIA · local region','BBB · local region'),
 'boiled_egg':('HIA · BOILED-Egg (Daina–Zoete 2016)','BBB · BOILED-Egg (Daina–Zoete 2016)'),
}
FOOTERS={
 'local':'Local heuristic approximation of passive permeability · not an experimental measure or validated SwissADME output',
 'boiled_egg':'Published BOILED-Egg contours (Daina & Zoete 2016) evaluated with RDKit descriptors · not the authors’ WLOGP, '
              'not an experimental measure, and the published accuracy does not apply',
}


def bounds(nodes):
    xs=[n['x'] for n in nodes];ys=[n['y'] for n in nodes]
    xmin,xmax=min([0]+xs),max([200]+xs);ymin,ymax=min([-2]+ys),max([7]+ys)
    return xmin-0.025*(xmax-xmin),xmax+0.025*(xmax-xmin),ymin-0.04*(ymax-ymin),ymax+0.04*(ymax-ymin)


def tick_values(low,high,count=5):
    raw=(high-low)/count;power=10**math.floor(math.log10(raw))
    step=next(v for v in (1,2,2.5,5,10) if v*power>=raw)*power
    start=math.ceil(low/step)*step
    return [start+i*step for i in range(int((high-start)/step)+1)]


def egg_png(model):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.patches import Ellipse,Patch,Polygon
    from matplotlib.ticker import MaxNLocator
    fig=Figure(figsize=(12,7),layout='constrained');FigureCanvasAgg(fig)
    ax=fig.subplots();ax.set_facecolor('#EEF2F7');ax.set_axisbelow(True)
    ax.grid(color='#CBD5E1',linewidth=.6,alpha=.45)
    model_name=model.get('barrier_model') or 'local'
    if model_name=='boiled_egg':
        from .boiled_egg import BBB,HIA,trace
        # Drawn largest first so the BBB yolk stays visible inside the HIA white.
        for name in (HIA,BBB):
            ax.add_patch(Polygon(trace(name,points=240),closed=True,facecolor=PUBLISHED_FILL[name],
                edgecolor='#94A3B8',linewidth=1,zorder=1))
    else:
        for cx,cy,rx,ry,color in REGIONS:
            ax.add_patch(Ellipse((cx,cy),2*rx,2*ry,facecolor=color,edgecolor='#94A3B8',linewidth=1,zorder=1))
    markers={'BBB+':'o','BBB-':'s','unknown':'^'}
    for label in ('BBB+','BBB-','unknown'):
        nodes=[n for n in model['nodes'] if (n['properties'].get('BBB') if n['properties'].get('BBB') in COLORS else 'unknown')==label]
        # The fill stays the BBB classification. In a composition the outline
        # names the included file each point came from; a single file keeps the
        # white outline, so its figure is unchanged.
        rings=[n.get('set_color') for n in nodes]
        if nodes:ax.scatter([n['x'] for n in nodes],[n['y'] for n in nodes],c=COLORS[label],marker=markers[label],
            edgecolors=[r or 'white' for r in rings] if any(rings) else 'white',
            linewidths=1.1 if any(rings) else .6,alpha=.8,s=45,label=label,zorder=3)
    xmin,xmax,ymin,ymax=bounds(model['nodes'])
    ax.set(xlim=(xmin,xmax),ylim=(ymin,ymax),xlabel='TPSA (Å²)',ylabel='WLOGP (Wildman–Crippen)',title=model['title'])
    ax.xaxis.set_major_locator(MaxNLocator(6));ax.yaxis.set_major_locator(MaxNLocator(6))
    for spine in ('top','right'):ax.spines[spine].set_visible(False)
    handles,labels=ax.get_legend_handles_labels()
    members=(model.get('composition') or {}).get('members') or []
    if len(members)<2:
        handles+=[Patch(facecolor='white',edgecolor='#94A3B8'),Patch(facecolor='#FFE39A',edgecolor='#94A3B8')]
        labels+=list(REGION_LABELS[model_name])
    else:
        # The outline in the legend must name a file, so the classification
        # entries drop the outline their first point happened to carry.
        from matplotlib.lines import Line2D
        handles=[Line2D([],[],linestyle='none',marker=markers[label],markerfacecolor=COLORS[label],
            markeredgecolor='#94A3B8',markeredgewidth=.6,markersize=7,alpha=.8) for label in labels]
        handles+=[Patch(facecolor='white',edgecolor='#94A3B8'),Patch(facecolor='#FFE39A',edgecolor='#94A3B8')]
        labels=labels+list(REGION_LABELS[model_name])
        handles+=[Patch(facecolor='#F8FAFD',edgecolor=member['color'],linewidth=1.4) for member in members]
        labels+=[member['label'] for member in members]
    ax.legend(handles,labels,loc='upper center',bbox_to_anchor=(.5,1),ncol=3,fontsize=9,framealpha=.9)
    fig.supxlabel(FOOTERS[model_name],fontsize=9,color='#64748B')
    stream=io.BytesIO();fig.savefig(stream,format='png',dpi=200);return stream.getvalue()
