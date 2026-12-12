"""Chemical profile of every connected component of a saved network (#96).

A profile describes structures only: how often each Bemis–Murcko scaffold
occurs among the compounds of a component. It is derived on demand from the
graph artifact, which is never rewritten. The shared fragment (MCS) answers a
different question and is calculated apart, by request.
"""
import csv
import io
import json
from collections import Counter

from .molecular_parsing import mol_from_smiles
from .network_analysis import NetworkAnalysis

SCHEMA=1
# Change whenever the same network could yield a different profile: it is part
# of the key of the cached views.
VERSION=2
PREDOMINANT_SUPPORT=.5
PREDOMINANT_COMPOUNDS=3
PARAMETERS=dict(stereochemistry=False,mixtures='largest_fragment',ties='all',
    acyclic='counted_in_support_denominator',predominant_support_above=PREDOMINANT_SUPPORT,
    predominant_min_compounds=PREDOMINANT_COMPOUNDS)
PROGRESS_STEP=200


class ProfileCancelled(Exception):
    """The reader interrupted the calculation; nothing is cached."""


def rdkit_version():
    from rdkit import rdBase
    return rdBase.rdkitVersion


def main_fragment(molecule):
    """The largest fragment of a salt or mixture, and whether there were others.

    Heavy atoms decide, then mass; equal fragments fall back to the canonical
    SMILES so the choice never depends on the order they were written in.
    """
    from rdkit import Chem
    from rdkit.Chem import Descriptors
    fragments=Chem.GetMolFrags(molecule,asMols=True)
    if len(fragments)<2:return molecule,False
    return min(fragments,key=lambda f:(-f.GetNumHeavyAtoms(),-round(Descriptors.MolWt(f),3),Chem.MolToSmiles(f))),True


def structure(smiles):
    """One compound as (status, scaffold SMILES, mixture).

    Stereochemistry is left out: enantiomers share a scaffold. An acyclic
    compound is valid and has an empty scaffold.
    """
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold
    if not isinstance(smiles,str) or not smiles.strip():return 'missing','',False
    molecule=mol_from_smiles(smiles)
    if molecule is None or not molecule.GetNumAtoms():return 'invalid','',False
    molecule,mixture=main_fragment(molecule)
    return 'valid',Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(molecule),isomericSmiles=False),mixture


def structures(nodes,progress=None,cancelled=None):
    result={};known={};total=len(nodes)
    for index,node in enumerate(nodes):
        if index%PROGRESS_STEP==0:
            if cancelled is not None and cancelled.is_set():raise ProfileCancelled
            if progress:progress(index,total)
        smiles=node['properties'].get('canonical_smiles')
        key=smiles if isinstance(smiles,str) else None
        if key not in known:known[key]=structure(smiles)
        result[node['id']]=known[key]
    if progress:progress(total,total)
    return result


def topology(graph,members):
    """Bridges and articulation points of one component (#94 · E6).

    A bridge is a relationship whose removal splits the component; an
    articulation point is a compound that holds it together. Both are linear in
    the size of the component, and neither is calculated for an isolated node.
    """
    import networkx as nx
    if len(members)<2:return dict(n_bridges=None,n_articulations=None,bridge_fraction=None)
    component=graph.subgraph(members)
    bridges=sum(1 for _ in nx.bridges(component));total=component.number_of_edges()
    return dict(n_bridges=bridges,n_articulations=sum(1 for _ in nx.articulation_points(component)),
        bridge_fraction=bridges/total if total else None)


def group_profile(identifier,members,edges,compounds,shape=None):
    """Scaffold frequency and basic statistics of one component."""
    found=[compounds[member] for member in members]
    n=len(found);valid=[item for item in found if item[0]=='valid']
    counts=Counter(scaffold for _,scaffold,_ in valid if scaffold)
    status='not_applicable' if n<2 else 'missing_structures' if not valid else 'partial' if len(valid)<n else 'complete'
    highest=max(counts.values(),default=0)
    top=[dict(smiles=scaffold,count=count,support=count/len(valid),
              predominant=n>=PREDOMINANT_COMPOUNDS and count/len(valid)>PREDOMINANT_SUPPORT)
         for scaffold,count in sorted(counts.items()) if count==highest] if n>1 else []
    scores=[score for score in edges if score is not None]
    return dict(id=identifier,status=status,members=members,n=n,n_valid=len(valid),
        n_invalid=sum(item[0]=='invalid' for item in found),n_missing=sum(item[0]=='missing' for item in found),
        n_acyclic=sum(not scaffold for _,scaffold,_ in valid),n_mixtures=sum(mixture for *_,mixture in valid),
        n_scaffolds=len(counts),edges=len(edges),density=2*len(edges)/(n*(n-1)) if n>1 else None,
        score=dict(min=min(scores),mean=sum(scores)/len(scores),max=max(scores)) if scores else None,
        # Distinct scaffolds per compound with a valid structure: 1 means every
        # compound has its own scaffold, and a low value means one family.
        scaffold_diversity=len(counts)/len(valid) if valid else None,
        top_scaffolds=top,**(shape or dict(n_bridges=None,n_articulations=None,bridge_fraction=None)))


def profile(model,progress=None,cancelled=None):
    """Every component of the saved network, numbered as the viewer numbers them."""
    compounds=structures(model['nodes'],progress,cancelled)
    analysis=NetworkAnalysis(model);groups=[]
    # Membership by node keeps this linear; one subgraph per component of a
    # network with thousands of isolated compounds would not be.
    component={node:i for i,group in enumerate(analysis.components,1) for node in group}
    edges={i:[] for i in range(1,len(analysis.components)+1)}
    for source,target,attributes in analysis.graph.edges(data=True):
        edges[component[source]].append(attributes.get('value'))
    for index,members in enumerate(analysis.components,1):
        if index%PROGRESS_STEP==0 and cancelled is not None and cancelled.is_set():raise ProfileCancelled
        groups.append(group_profile(index,sorted(members),edges[index],compounds,topology(analysis.graph,members)))
    return dict(schema=SCHEMA,analysis_id=model.get('analysis_id',''),title=model.get('title',''),
        source_sha256=model.get('dashboard_context',{}).get('sha256',''),
        origin=model.get('origin',{}),network_method=model.get('network_method',[]),
        universe='full',grouping='component',
        method=dict(name='murcko_frequency',version=VERSION,parameters=dict(PARAMETERS),rdkit=rdkit_version()),
        totals={key:sum(group[key] for group in groups) for key in
                ('n','n_valid','n_invalid','n_missing','n_acyclic','n_mixtures','edges')}|{'components':len(groups)},
        groups=groups)


FIELDS=('analysis_id','component','status','compounds','valid','invalid','missing','acyclic','mixtures','edges','density',
    'score_min','score_mean','score_max','distinct_scaffolds','scaffold_diversity','bridges','articulations','bridge_fraction',
    'top_scaffolds','top_scaffold_count','support','support_text',
    'predominant','method','method_parameters','rdkit','network_method','source_file','source_sha256')


def profile_csv(data):
    """One row per component; tied scaffolds share a cell, separated by ' | '."""
    stream=io.StringIO(newline='');writer=csv.DictWriter(stream,fieldnames=FIELDS);writer.writeheader()
    constant=dict(analysis_id=data['analysis_id'],method=data['method']['name'],rdkit=data['method']['rdkit'],
        method_parameters=json.dumps(data['method']['parameters'],sort_keys=True),
        network_method=json.dumps(data['network_method'],ensure_ascii=False),
        source_file=(data['origin'] or {}).get('file',''),source_sha256=data['source_sha256'])
    for group in data['groups']:
        top=group['top_scaffolds'];score=group['score'] or {};first=top[0] if top else None
        writer.writerow(dict(constant,component=group['id'],status=group['status'],compounds=group['n'],valid=group['n_valid'],
            invalid=group['n_invalid'],missing=group['n_missing'],acyclic=group['n_acyclic'],mixtures=group['n_mixtures'],
            edges=group['edges'],density=group['density'],score_min=score.get('min'),score_mean=score.get('mean'),score_max=score.get('max'),
            distinct_scaffolds=group['n_scaffolds'],scaffold_diversity=group['scaffold_diversity'],
            bridges=group['n_bridges'],articulations=group['n_articulations'],bridge_fraction=group['bridge_fraction'],
            top_scaffolds=' | '.join(item['smiles'] for item in top),
            top_scaffold_count=first['count'] if first else '',support=first['support'] if first else '',
            support_text=f'{first["count"]}/{group["n_valid"]} ({first["support"]:.0%})' if first else '',
            predominant=bool(first and first['predominant'])))
    return stream.getvalue().encode('utf-8-sig')


def component_mcs(model,component,timeout,limit,cancelled):
    """The fragment shared by every compound of one component, by request.

    Salts contribute their largest fragment, as in the profile. A compound
    without a readable structure makes the result unavailable: it is never
    dropped silently.
    """
    from rdkit import Chem
    from .network_scaffolds import common
    components=NetworkAnalysis(model).components
    if type(component) is not int or not 1<=component<=len(components):raise ValueError('Componente conectado inválido.')
    members=components[component-1];rows=[];mixtures=0
    # common() refuses a group above the limit; do not parse it first.
    parse=len(members)<=limit
    smiles={node['id']:node['properties'].get('canonical_smiles') for node in model['nodes'] if node['id'] in members}
    for member in sorted(members):
        value=smiles[member]
        if parse and isinstance(value,str) and (molecule:=mol_from_smiles(value)) is not None:
            fragment,mixture=main_fragment(molecule)
            if mixture:value=Chem.MolToSmiles(fragment);mixtures+=1
        rows.append((member,value))
    result=common(rows,timeout,limit,cancelled)
    if result['status']=='cancelled':raise ProfileCancelled
    return dict(result,component=component,n_mixtures=mixtures,rdkit=rdkit_version())
