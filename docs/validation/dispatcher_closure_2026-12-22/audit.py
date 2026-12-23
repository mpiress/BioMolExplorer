"""Audit the identities #154 moved, including the one that split into three.

Takes the repository root. Reads the identities before the rule from the JSON
written by ``dump.py`` on a master tree, computes the ones after it from the
working tree, and rewrites ``processing_compatibility.json`` in place.
"""
import json,sys
from collections import defaultdict
from pathlib import Path

root=Path(sys.argv[1]);before=json.loads(Path(sys.argv[2]).read_text())
sys.path.insert(0,str(root/'src'))
from biomolexplorer.operations import OPERATIONS
from biomolexplorer.stage_cache import operation_digest

after={name:operation_digest(name) for name in sorted(OPERATIONS)}
moved={name for name in after if before[name]!=after[name]}
target=root/'src'/'biomolexplorer'/'resources'/'processing_compatibility.json'
document=json.loads(target.read_text())
# The file round-trips exactly with these arguments and a trailing newline;
# anything else rewrites every line and buries the change.
assert json.dumps(document,indent=2,ensure_ascii=False)+'\n'==target.read_text(),'round-trip'

destinations=defaultdict(set)
for name in moved:destinations[before[name]].add(after[name])
split={old for old,new in destinations.items() if len(new)>1}
assert len(split)==1,split

owners=defaultdict(set)
for section,value in document.items():
    if section=='aliases' or not isinstance(value,(list,dict)):continue
    for entry in (value if isinstance(value,list) else value.get('entries') or ()):
        if isinstance(entry,dict) and entry.get('operation') and entry.get('previous'):
            owners[entry['previous']].add(entry['operation'])

flat=document['aliases'];qualified=document['operation_aliases']
report={'repointed_flat':0,'new_flat':0,'repointed_qualified':0,'moved_to_qualified':0,'new_sections':[]}

# A value that stays one identity is repaired where it already is.
for old,new in sorted((old,next(iter(new))) for old,new in destinations.items() if old not in split):
    for key,value in list(flat.items()):
        if value==old:flat[key]=new;report['repointed_flat']+=1
    for operation,entries in qualified.items():
        for key,value in list(entries.items()):
            if value==old:entries[key]=new;report['repointed_qualified']+=1
    assert old not in flat,old
    flat[old]=new;report['new_flat']+=1

# The split: four operations shared one identity and now compute three. No
# value indexed by the digest alone can say which, so every key that reached it
# leaves the flat map for the qualified section of each operation that had it.
old=next(iter(split))
sharers=sorted(name for name in moved if before[name]==old)
for key in [key for key,value in flat.items() if value==old]+[old]:
    having=sorted(owners.get(key) or sharers)
    assert set(having)<=set(sharers),(key,having)
    for operation in having:
        section=qualified.setdefault(operation,{})
        if operation not in document['operation_aliases'] or not section:report['new_sections'].append(operation)
        section[key]=after[operation];report['moved_to_qualified']+=1
    flat.pop(key,None)
for operation in sharers:
    for key,value in list(qualified.get(operation,{}).items()):
        if value!=after[operation]:qualified[operation][key]=after[operation];report['repointed_qualified']+=1

document['audit_2026_12_22_issue_154_dispatcher_closure']={
 'reason':(
  'validate_file e um despachante com um ramo por especie de artefato, cada ramo importando localmente '
  'o leitor daquela especie, e input_validation esta semeado no fecho de toda operacao (#154). O '
  'caminhamento e sintatico -- ast sobre o arquivo inteiro, nao sobre o ramo que executa -- entao toda '
  'identidade carregava o leitor de toda especie: um comentario no leitor do ZINC movia a identidade do '
  'admet, que so pode receber uma tabela de compostos. Medido antes da regra, 23 arquivos moviam 16 ou '
  'mais das 18 identidades. A regra nova decide pelo contrato e nao pelo nome de uma operacao: '
  'KIND_MODULES guarda os arquivos que existem so para servir certas especies e ficam fora do fecho de '
  'quem nao as recebe por porta nenhuma, DISPATCH_READERS guarda os que servem tambem a outros fins e '
  'por isso so tem a porta do despachante fechada, e kind_readers le em INPUT_PORTS e output_kind quem '
  'pode receber ou produzir cada especie. Nenhuma ciencia mudou: o que mudou foi de quais arquivos cada '
  'identidade e feita. A mesma regra conserta a direcao contraria, que era a perigosa: a exclusao do '
  'bloco md_* estava presa ao nome dynamics_dock6, mas gnina_rescoring e pose_validation aceitam '
  'receptor_pdb e molecular_poses, e as duas especies caem no ramo que chama md_inputs.validate_structure, '
  'de modo que endurecer aquela validacao nao invalidava um rescoring feito sob a regra frouxa. Agora '
  'md_inputs pertence ao fecho das duas, e por isso as identidades delas tambem se movem aqui. '
  'visualizations ficou declarado e deliberadamente aberto, em UNGATED: validate_bundle manda qualquer '
  'imagem dentro de um pacote de qualquer especie para o ramo da visualizacao, entao nenhum conjunto de '
  'especies descreve quem pode executar load_view. Duas portas que alcancam um ramo por fora das portas '
  'da operacao foram conferidas uma a uma: md_inputs.validate_structure devolve structures ao despachante '
  'mas recusa o que nao for .pdb antes disso, e read_selected so e importado para .cif/.mmcif; e '
  'molecule_quality.sanitize_csv deduz a especie das colunas da propria tabela, o que alcanca apenas os '
  'ramos de CSV, onde nada e importado. O caso dificil deste arquivo: 06bf4a68 era a identidade de '
  'expand_similar_compounds, retrieve_compounds, retrieve_structures e retrieve_zinc ao mesmo tempo, e as '
  'quatro passaram a computar tres valores diferentes, porque zinc_retrieval saiu do fecho de quem nao '
  'recebe zinc_urls e structure_selection saiu do fecho de quem nao recebe structures. Um valor indexado '
  'so pelo digest nao pode dizer qual das quatro, entao as 17 chaves planas que chegavam nele, e ele '
  'proprio, sairam do mapa plano para a secao qualificada de cada operacao que as teve -- sete delas com '
  'dono registrado nas auditorias anteriores, as dez restantes atribuidas as quatro, que sao as unicas '
  'cuja identidade instalada era aquele valor.'),
 'entries':[{'operation':name,'current':after[name],'previous':before[name]} for name in sorted(moved)]}

target.write_text(json.dumps(document,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({'moved':sorted(moved),'split':sorted(sharers),**report},indent=1))
