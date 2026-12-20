"""Visual workflow contracts, independent of UI controls and scientific imports."""
import copy
import math

from .catalog import LABELS, operation_fields, field_label
from .pipeline import validate_pipeline
from .bindings import sources, dependencies, pack

NODE_WIDTH = 290
CANVAS_WIDTH = 12000
CANVAS_HEIGHT = 40000
ROW_SPACING = 360
COLUMN_SPACING = 390
LAYOUT_COLUMNS = 30
PLACEMENT_COLUMNS = 8
PORT_LABELS = {'base_input_path':'Dados de entrada','base_selected_mols':'Compostos',
               'similarity_path':'Similaridades',
               'base_vina_path':'Resultados Vina','base_dock6_path':'Resultados DOCK6','base_gnina_path':'Resultados GNINA'}
OUTPUTS = {
    'dynamics_dock6': {'dynamics','molecular_poses','receptor_pdb'},
    'retrieve_pubchem': {'compounds'},
    'retrieve_compounds': {'compounds','chembl'}, 'expand_similar_compounds': {'compounds'},
    'retrieve_zinc': {'compounds'}, 'retrieve_structures': {'structures'},
    'prepare_structures': {'prepared_structures','compounds','receptor_pdb','molecular_poses'}, 'redocking': {'structures','prepared_structures','redocking','receptor_pdb'},
    'admet': {'compounds'}, 'fingerprints': {'fingerprints','compounds'}, 'similarity': {'similarity'},
    'graphs': {'compounds'}, 'docking_vina': {'vina','compounds','molecular_poses','receptor_pdb'}, 'docking_dock6': {'dock6','compounds','molecular_poses','receptor_pdb'}, 'consensus': {'scores','compounds'},
}
INPUTS = {
    'dynamics_dock6': {'base_input_path':{'receptor_pdb'},'base_selected_mols':{'compounds','molecular_poses'}},
    'retrieve_pubchem': {'base_input_path':{'compounds'}},
    'expand_similar_compounds': {'base_input_path':{'chembl'}},
    'retrieve_zinc': {'base_input_path':{'zinc_urls'}},
    'admet': {'base_input_path':{'compounds'}}, 'fingerprints': {'base_input_path':{'compounds'}},
    'similarity': {'base_input_path':{'fingerprints'}},
    'graphs': {'similarity_path':{'similarity'}},
    'prepare_structures': {'base_input_path':{'structures','prepared_structures'},'base_selected_mols':{'compounds'}},
    'redocking': {'base_input_path':{'structures','prepared_structures'}},
    'docking_vina': {'base_input_path':{'structures','prepared_structures'},'base_selected_mols':{'compounds','vina','dock6'}},
    'docking_dock6': {'base_input_path':{'structures','prepared_structures'},'base_selected_mols':{'compounds','vina','dock6'}},
    'consensus': {'base_vina_path':{'vina'},'base_dock6_path':{'dock6'},'base_gnina_path':{'gnina_docking','gnina'}},
}
# The typed contract is authoritative.  These legacy-shaped views keep the
# existing editor API stable while the UI and executor consume one definition.
from .artifact_contracts import OUTPUT_PORTS as _OUTPUT_PORTS, INPUT_PORTS as _INPUT_PORTS
from .artifact_contracts import output_types as _declared_types
# Internal ports publish results for inspection, not for another block to
# consume, so they are absent from the types the canvas may connect.
OUTPUTS={operation:_declared_types(operation,connectable=True) for operation in _OUTPUT_PORTS}
INPUTS={operation:{field:set(kinds) for field,kinds in ports.items()}
        for operation,ports in _INPUT_PORTS.items()}
# These inputs are configured with uploaded files, never with canvas connections.
EXTERNAL_INPUTS = {'graphs': {'base_input_path': {'compounds'}}}


def input_types(stage, field):
    if stage['operation']=='redocking' and field=='base_input_path':
        return {'structures'} if stage['parameters'].get('prepare_complex',True) else {'prepared_structures'}
    return INPUTS.get(stage['operation'],{}).get(field,set())


def output_types(stage):
    """Declared data types and narrow semantic aliases; no wildcard outputs."""
    if stage.get('provided_results'):
        result={stage['provided_results']['kind']}
    elif stage['operation']=='import_results':
        params=stage['parameters'];types=params.get('asset_types') or {}
        values=[types.get(asset,params.get('kind','other')) for asset in params.get('asset_ids',[])] if types else [params.get('kind','other')]
        result={value for value in values if isinstance(value,str)}
    else:result=set(OUTPUTS.get(stage['operation'],()))
    return artifact_types(result)


def artifact_types(kinds):
    """Semantic roles shared by graph outputs and uploaded-file selectors."""
    result=set(kinds)
    if 'structures' in result:result.add('receptor_pdb')
    if result & {'vina','dock6','gnina','gnina_docking'}:result.add('molecular_poses')
    return result


def input_ports(stage):
    operation=stage['operation']
    if operation=='import_results' or stage.get('provided_results'):
        return []
    if operation=='retrieve_pubchem' and stage['parameters'].get('reference_source')=='manual':return []
    fields={f['name']:f for f in operation_fields(operation)}
    return [{'field':field,'label':'Targets' if operation=='dynamics_dock6' and field=='base_input_path' else field_label(operation,field) if field=='base_input_path' or operation in ('pose_validation','gnina_rescoring') else PORT_LABELS[field], 'types':input_types(stage,field),
             'required': fields[field]['required'] or operation in ('retrieve_pubchem','expand_similar_compounds','consensus') or operation in ('prepare_structures','pose_validation','gnina_rescoring') and field=='base_selected_mols'}
            for field,types in INPUTS.get(operation,{}).items()]


def compatible(source,target,field):
    if target.get('provided_results') or target['operation']=='import_results':return False
    if target['operation']=='retrieve_pubchem' and target['parameters'].get('reference_source')=='manual':return False
    if source['operation']=='prepare_structures' and target['operation'] in ('docking_vina','docking_dock6','docking_gnina'):
        # GNINA docks against the rigid PDBQT Vina uses, so a preparation that
        # produced only DOCK6's formats cannot feed it either.
        engine='dock6' if target['operation']=='docking_dock6' else 'vina'
        if source['parameters'].get('docking_engines','both') not in ('both',engine):return False
    if target['operation']=='graphs' and source['operation']!='similarity':
        return False
    return source['id']!=target['id'] and bool(output_types(source) & input_types(target,field))


def connect(stages, source_id, target_id, field):
    by_id={s['id']:s for s in stages}
    if source_id not in by_id or target_id not in by_id:
        raise ValueError('O bloco da conexão não existe.')
    source,target=by_id[source_id],by_id[target_id]
    if not compatible(source,target,field):
        raise ValueError('Dados incompatíveis. Escolha uma saída do tipo esperado por esta entrada.')
    if not source.get('enabled',True):
        raise ValueError('Ative o bloco de origem antes de conectá-lo.')
    candidate=copy.deepcopy(stages)
    proposed=next(s for s in candidate if s['id']==target_id)
    old=proposed.setdefault('bindings',{}).get(field)
    from .artifact_contracts import output_port
    reference={'stage':source_id,'selector':'auto'}
    port=output_port(source['operation'],input_types(target,field))
    if port:reference['output_port']=port
    # Reconnecting a producer whose files were already curated keeps that
    # choice instead of adding a parallel ``auto`` edge for the same pair.
    proposed['bindings'][field]=pack((sources(old) if old else [])+[reference],collapse=True)
    if target['operation'] in ('prepare_structures','docking_vina','docking_dock6','docking_gnina') and field=='base_input_path':
        proposed['parameters']['receptor_prepared']='prepared_structures' in output_types(source)
    if target['operation']=='consensus' and field=='base_vina_path':
        proposed['bindings']['base_input_path']=copy.deepcopy(proposed['bindings']['base_vina_path'])
    validate_pipeline(candidate)
    target['bindings']=proposed['bindings']
    target['parameters']=proposed['parameters']
    if len(sources(target['bindings'][field]))>1 and 'input_processing' not in target:
        target['input_processing']='individual'
    target['parameters'].pop(field,None)
    if field=='base_input_path' and 'target' in target['parameters'] and 'target' in source['parameters']:
        target['parameters']['target']=source['parameters']['target']
    if target['operation']=='expand_similar_compounds':
        target['parameters']['search_term']=source['parameters']['search_term']
    if target['operation']=='retrieve_pubchem':target['parameters']['reference_source']='compounds'


def reset_input_configuration(stage,field):
    """Drop selections derived from inputs that are no longer connected."""
    operation=stage['operation']
    if operation in ('prepare_structures','redocking','docking_vina','docking_dock6','docking_gnina','dynamics_dock6'):
        from .catalog import new_stage
        defaults=new_stage(operation)
        stage['parameters']=defaults['parameters']
        stage['templates']=defaults['templates']
        stage.pop('provided_results',None)
    elif operation=='retrieve_pubchem' and field=='base_input_path':
        stage['parameters'].pop('compound_id',None)


def disconnect(stage,field):
    stage.get('bindings',{}).pop(field,None)
    if stage['operation']=='consensus' and field=='base_vina_path':
        stage.get('bindings',{}).pop('base_input_path',None)
    reset_input_configuration(stage,field)


def remove(stages, stage_id):
    for stage in stages:
        for field,binding in list(stage.get('bindings',{}).items()):
            remaining=[b for b in sources(binding) if b.get('stage')!=stage_id]
            removed=len(remaining)!=len(sources(binding))
            if remaining:
                stage['bindings'][field]=pack(remaining)
                if removed:reset_input_configuration(stage,field)
            else:
                disconnect(stage,field)
        stage['depends_on']=[s for s in stage.get('depends_on',[]) if s!=stage_id]
    stages[:]=[s for s in stages if s['id']!=stage_id]


def node_height(stage):
    return 168+len(input_ports(stage))*34


def position(stage,index=0):
    value=stage.get('position')
    if isinstance(value,dict) and all(type(value.get(k)) in (int,float) and math.isfinite(value[k]) for k in ('x','y')):
        return bounded_position(value['x'],value['y'],stage)
    return bounded_position(60+(index%PLACEMENT_COLUMNS)*COLUMN_SPACING,64+(index//PLACEMENT_COLUMNS)*ROW_SPACING,stage)


def bounded_position(x,y,stage):
    return {'x':max(24,min(CANVAS_WIDTH-NODE_WIDTH-24,float(x))),
            'y':max(24,min(CANVAS_HEIGHT-node_height(stage)-24,float(y)))}


def available_position(stages,stage,x=None,y=None):
    """Place a new/copy/drop node in a free region, preserving existing positions."""
    def free(candidate):
        for i,other in enumerate(stages):
            p=position(other,i)
            if (candidate['x']<p['x']+NODE_WIDTH+24 and candidate['x']+NODE_WIDTH+24>p['x'] and
                candidate['y']<p['y']+node_height(other)+24 and candidate['y']+node_height(stage)+24>p['y']):
                return False
        return True
    if x is not None and y is not None:
        preferred=bounded_position(x,y,stage)
        if free(preferred):return preferred
        for radius in range(1,12):
            for dx,dy in ((radius,0),(0,radius),(-radius,0),(0,-radius),(radius,radius)):
                candidate=bounded_position(x+dx*COLUMN_SPACING,y+dy*ROW_SPACING,stage)
                if free(candidate):return candidate
    for index in range(1000):
        candidate=bounded_position(60+(index%PLACEMENT_COLUMNS)*COLUMN_SPACING,64+(index//PLACEMENT_COLUMNS)*ROW_SPACING,stage)
        if free(candidate):return candidate
    raise ValueError('Não há espaço livre para adicionar o bloco. Organize o pipeline.')


def arrange(stages):
    order=validate_pipeline(stages)
    levels,rows={},{}
    by_id={s['id']:s for s in stages}
    for stage_id in order:
        stage=by_id[stage_id]
        parents=dependencies(stage)
        level=max((levels[p]+1 for p in parents),default=0)
        levels[stage_id]=level
        row=rows.get(level,0)
        rows[level]=row+1
    band_y=64
    for band in range(max(levels.values(),default=0)//LAYOUT_COLUMNS+1):
        counters={}
        for stage in stages:
            level=levels[stage['id']]
            if level//LAYOUT_COLUMNS!=band: continue
            row=counters.get(level,0); counters[level]=row+1
            stage['position']=bounded_position(60+(level%LAYOUT_COLUMNS)*COLUMN_SPACING,band_y+row*ROW_SPACING,stage)
        band_y+=max(counters.values(),default=1)*ROW_SPACING+80



def stage_issues(stage):
    issues=[]
    if not stage.get('enabled',True):
        return ['Bloco desativado']
    if stage.get('provided_results'):
        return []
    if stage['operation']=='import_results':
        return [] if stage['parameters'].get('asset_ids') else ['Selecione seus arquivos']
    if stage['operation']=='graphs' and not any(stage.get('bindings',{}).get(k) or stage['parameters'].get(k)
            for k in ('similarity_path','graph_inputs')):
        issues.append('Conecte Calcular similaridade ou envie um CSV de similaridade')
    for port in input_ports(stage):
        if port['required'] and not stage.get('bindings',{}).get(port['field']) and not stage['parameters'].get(port['field']):
            issues.append('Conecte '+port['label'].lower())
    for field in operation_fields(stage['operation']):
        if field['required'] and not field['path'] and stage['parameters'].get(field['name']) in (None,''):
            issues.append('Configure '+LABELS.get(field['name'],field['name']).lower())
    return issues
