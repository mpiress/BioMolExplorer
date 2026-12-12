"""Threshold sensitivity of a saved network (#94 · E6).

Only thresholds at or above the one of the execution can be answered: the pairs
below it were never written, so a lower threshold would need the fingerprints
and a new run. Nothing here rewrites the artifact.
"""
STEPS=(5,10,15,20)


def scale_of(values):
    """Saved scores are fractions of 1; thresholds are written as percentages."""
    return 100 if values and max(values)<=1 else 1


def sensitivity(model,steps=STEPS,cancelled=None):
    """Components, largest component and isolated compounds at higher cut-offs."""
    import networkx as nx
    from .component_profiles import ProfileCancelled
    edges=[(edge['source'],edge['target'],float(edge['value'])) for edge in model['edges']]
    values=[value for *_,value in edges];scale=scale_of(values)
    nodes=[node['id'] for node in model['nodes']]
    origin=model.get('origin') or {}
    base=origin.get('threshold')
    recorded=base is not None
    if base is None:base=min(values)*scale if values else 0
    rows=[]
    for step in (0,)+tuple(steps):
        if cancelled is not None and cancelled.is_set():raise ProfileCancelled
        cut=base+step
        graph=nx.Graph();graph.add_nodes_from(nodes)
        graph.add_edges_from((a,b) for a,b,value in edges if value*scale>=cut-1e-9)
        sizes=sorted((len(group) for group in nx.connected_components(graph)),reverse=True)
        rows.append(dict(threshold=round(cut,3),step=step,edges=graph.number_of_edges(),
            components=len(sizes),largest=sizes[0] if sizes else 0,
            isolated=sum(1 for size in sizes if size==1)))
    return dict(base=round(base,3),recorded=recorded,steps=list(steps),rows=rows,
        notice=('Somente limiares iguais ou maiores que o da execução: as relações abaixo dele não foram gravadas. '
                +('' if recorded else 'O limiar da execução não está registrado neste resultado; a linha inicial usa o menor escore presente.')))
