"""Several ADMET result files presented as one EGG plot.

The composition only gathers points that each included file already carries:
no descriptor is recomputed and no classification is revised here.  What it
adds is provenance -- which included file each point came from -- so that a
plot assembled from more than one analysis can still be read set by set.

A compound that the included files describe identically is one point of the
plot, marked as belonging to every set that holds it.  A compound that two
files place at different coordinates or classify differently is *not* merged:
the records are kept apart, named after their set, because deciding between
them would silently pick one analysis over another.
"""

SET_KEY = 'Conjuntos incluídos'
# A point present in more than one set belongs to no single colour.
SHARED = '#172B4D'
# None of these is the orange or the blue of the BBB classification: the fill
# of a point states the science, and the outline only says where it came from.
PALETTE = ('#16A34A', '#9333EA', '#DB2777', '#0D9488', '#CA8A04', '#4F46E5', '#7C2D12', '#475569')
LIMIT = len(PALETTE)


def _signature(node):
    """What makes two records of one compound the same point of the plot."""
    properties = node.get('properties', {})
    return (round(float(node['x']), 6), round(float(node['y']), 6),
            str(properties.get('BBB', '')), str(properties.get('HIA', '')))


def _unique(identifier, taken):
    candidate = identifier
    suffix = 2
    while candidate in taken:
        candidate = identifier + ' (' + str(suffix) + ')'
        suffix += 1
    taken.add(candidate)
    return candidate


def _tagged(identifier, node, indexes, members):
    labels = [members[index]['label'] for index in indexes]
    properties = dict(node.get('properties', {}))
    properties[SET_KEY] = ' | '.join(labels)
    return dict(node, id=identifier, properties=properties, sets=labels,
                set_color=SHARED if len(indexes) > 1 else members[indexes[0]]['color'])


def _record(node, indexes, members, identifier):
    """One side of a disagreement: what a file says about this compound.

    Kept as the file wrote it, with the files that say the same thing named
    together.  ``node`` is the id of the point this record became on the plot,
    so a reader can go from the list to the point and back.
    """
    properties = node.get('properties', {})
    return {'node': identifier, 'sets': [members[index]['label'] for index in indexes],
            'paths': [members[index]['path'] for index in indexes],
            'x': float(node['x']), 'y': float(node['y']),
            'BBB': str(properties.get('BBB', '')) or None,
            'HIA': str(properties.get('HIA', '')) or None}


def compose(parts):
    """The nodes and the membership of one composed EGG plot.

    Each part is a dict with 'path', 'label' and 'nodes'; the nodes are the
    ones each file contributes after the subset filter the reader chose.
    """
    members = [dict(path=part['path'], label=part['label'], color=PALETTE[index % LIMIT],
                    compounds=len(part['nodes'])) for index, part in enumerate(parts)]
    grouped = {}
    order = []
    for index, part in enumerate(parts):
        for node in part['nodes']:
            if node['id'] not in grouped:
                grouped[node['id']] = []
                order.append(node['id'])
            grouped[node['id']].append((index, node))
    nodes = []
    taken = set()
    shared = 0
    split = []
    agreed = []
    divergent = []
    for identifier in order:
        distinct = {}
        for index, node in grouped[identifier]:
            distinct.setdefault(_signature(node), []).append((index, node))
        if len(distinct) == 1:
            indexes = sorted({index for index, _ in grouped[identifier]})
            if len(indexes) > 1:
                shared += 1
                agreed.append(identifier)
            nodes.append(_tagged(_unique(identifier, taken), grouped[identifier][0][1], indexes, members))
            continue
        split.append(identifier)
        # Every side of the disagreement is kept, and each point carries the
        # whole disagreement, so selecting one never hides the others.
        records = []
        produced = []
        for group in distinct.values():
            indexes = sorted({index for index, _ in group})
            name = identifier + ' · ' + members[indexes[0]]['label']
            tagged = _tagged(_unique(name, taken), group[0][1], indexes, members)
            nodes.append(tagged)
            produced.append(tagged)
            records.append(_record(group[0][1], indexes, members, tagged['id']))
        entry = {'id': identifier, 'records': records}
        divergent.append(entry)
        for tagged in produced:
            tagged['divergence'] = entry
    return {'nodes': nodes, 'members': members, 'shared': shared, 'split': split,
            'agreed': agreed, 'divergent': divergent}
