"""Audit presentation literals, dynamic templates and dictionary placeholders.

Run with PYTHONPATH=src python scripts/audit_localization.py [--output report.json].
Native tool output, editable values and user/scientific data are not translated.
"""
import argparse
import ast
import json
import re
from pathlib import Path
from string import Formatter

from biomolexplorer.i18n import ROOT,dictionary,locales
from biomolexplorer.ui.localization import Translator

# Portuguese is recognised by its accents and by words that no English
# presentation string contains. An accent is the cheap signal, and for a long
# time it was the only one, so a label written without one — 'Arquivo de
# ligantes', 'Origem', 'similaridade pronta' — was never examined at all and
# reached the reader untranslated with the audit reporting nothing. The second
# group below closes that gap. Every word in it is Portuguese and is not an
# English word, nor a chemical or file-format term: 'pose', 'data' and 'total'
# are deliberately absent, since they read the same in both languages.
PORTUGUESE=re.compile(r'[ãõçáéíóúêô]|\b(?:Analisando|Organizando|Criando|Restaurando|Excluindo|Entrando|Saindo|Importando|Exportando|Removendo|Concluindo|Identificando|Selecione|Aguarde|Carregando|Preparando|Salvando|Escolha|Nenhum|Nenhuma|Informe|Excluir|Gerando|Verificando|Processando|Calculando|Lendo|Não|Continuar|Fechar|Baixar|Cancelar'
                       r'|arquivo|arquivos|ligante|ligantes|alvo|alvos|origem|triagem|pesquisar'
                       r'|selecionado|selecionada|selecionados|selecionadas|composto|compostos'
                       r'|similaridade|estrutura|estruturas|entrada|entradas|etapa|etapas'
                       r'|resultado|resultados|falha|falhas|erro|consulte|remover|reutilizado'
                       r'|conclu(?:ir|ido|ida)|disponivel|indisponivel|receptor selecionado)\b',re.I)


def fields(value):
    return {field for _,field,_,_ in Formatter().parse(value) if field is not None}


def template(node,slots):
    if isinstance(node,ast.Constant) and isinstance(node.value,str):return node.value
    if isinstance(node,ast.JoinedStr):return ''.join(template(child.value if isinstance(child,ast.FormattedValue) else child,slots) for child in node.values)
    if isinstance(node,ast.BinOp) and isinstance(node.op,ast.Add):return template(node.left,slots)+template(node.right,slots)
    index=len(slots);slots.append(index);return '{'+str(index)+'}'


# The application package and the scientific layer beside it. The wrappers and
# the engines raise messages that the result views show to the reader word for
# word, so a package left out here is a part of the interface left unexamined.
PACKAGES=('biomolexplorer','caad','crawlers','kernel','wrappers')

# Objects whose string arguments are instructions to a machine, not words for a
# reader: a regular expression, or the name PyMOL gives a selection.
MACHINE_CALLERS={'re','cmd'}

# Text that is Portuguese and stays Portuguese, with the reason it is not a
# label. Keyed by file and text rather than by line, so that moving the code
# keeps the exemption and rewriting the text loses it.
NOT_PRESENTATION={
    ('src/biomolexplorer/pipeline.py','entrada'):
        'A fallback for a directory slug, written to disk and never read aloud.',
    ('src/biomolexplorer/compound_properties.py','arquivo'):
        "The provider recorded in a table's source column: data, kept as written.",
    ('src/biomolexplorer/choice_labels.py','similaridade '):
        'The vocabulary by which a composed label is split into its parts.',
    ('src/caad/graph_results.py','similaridade {0}'):
        'Written into the stored title of an analysis; the selector translates it.',
    ('src/caad/graph_results.py','similaridade pronta'):
        'Written into the stored title of an analysis; the selector translates it.',
    ('src/biomolexplorer/ui/localization.py','Etapa: {'):
        'A fragment the translator matches patterns with, not a label it shows.',
}


def ancestors(node,parents):
    """The expressions enclosing this one, nearest first.

    The walk ends at the statement the expression belongs to: what encloses a
    literal within its own statement says how the literal is used, while the
    function and module around that statement say nothing about it.
    """
    node=parents.get(id(node))
    while node is not None and not isinstance(node,ast.stmt):
        yield node
        node=parents.get(id(node))


def source_messages(root):
    for path in sorted(path for package in PACKAGES
                       for path in (root/'src'/package).rglob('*.py')):
        tree=ast.parse(path.read_text(encoding='utf-8'))
        parents={id(child):node for node in ast.walk(tree) for child in ast.iter_child_nodes(node)}
        for node in ast.walk(tree):
            parent=parents.get(id(node))
            if isinstance(parent,(ast.JoinedStr,ast.BinOp,ast.FormattedValue)):continue
            if isinstance(node,ast.Constant) and isinstance(node.value,str):value=node.value
            elif isinstance(node,ast.JoinedStr) or isinstance(node,ast.BinOp) and isinstance(node.op,ast.Add):value=template(node,[])
            else:continue
            if not PORTUGUESE.search(value) or value.startswith(('SELECT ','UPDATE ','INSERT ','DELETE ')):continue
            if isinstance(parent,ast.Expr):continue  # Docstrings.
            owner=parent
            while owner is not None and not isinstance(owner,(ast.Call,ast.stmt)):owner=parents.get(id(owner))
            if isinstance(owner,ast.Call) and isinstance(owner.func,ast.Attribute) and owner.func.attr in ('exception','debug','warning','info','error'):
                continue  # Raw diagnostics remain unchanged; stage_log presents them.
            if isinstance(owner,ast.Call) and isinstance(owner.func,ast.Attribute) and \
               isinstance(owner.func.value,ast.Name) and owner.func.value.id in MACHINE_CALLERS:
                continue  # A regular expression, or a name PyMOL gives a selection.
            if any(isinstance(ancestor,ast.Set) for ancestor in ancestors(node,parents)):
                continue  # A lookup vocabulary: tokens compared against, never shown.
            if (str(path.relative_to(root)),value) in NOT_PRESENTATION:
                continue
            yield str(path.relative_to(root)),node.lineno,value


def audit(root):
    errors=[];counts={};translate=Translator('en');messages=list(source_messages(root))
    for path,line,source in messages:
        probe=re.sub(r'\{(\d+)\}',lambda m:'SLOT'+m[1]+'VALUE',source)
        rendered=translate(probe)
        if PORTUGUESE.search(rendered):errors.append({'path':path,'line':line,'source':source,'rendered':rendered})
    for code in locales():
        counts[code]={}
        for kind in ('phrases','patterns','runtime','viewer','scene','methods'):
            reference=dictionary('en',kind);target=dictionary(code,kind);counts[code][kind]=len(target)
            for key,value in reference.items():
                # Portuguese phrase/pattern dictionaries support legacy English
                # aliases; new dictionaries use the canonical source keys.
                translated=target.get(key,target.get(value) if kind in ('phrases','patterns') else None)
                if translated is None:
                    errors.append({'language':code,'kind':kind,'missing':key});continue
                try:
                    if fields(value)!=fields(translated):errors.append({'language':code,'kind':kind,'placeholders':key})
                except ValueError as exc:errors.append({'language':code,'kind':kind,'invalid_format':key,'error':str(exc)})
    return {'presentation_expressions':len(messages),'catalogs':counts,'errors':errors}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path);args=parser.parse_args()
    result=audit(Path(__file__).resolve().parents[1]);data=json.dumps(result,ensure_ascii=False,indent=2)
    if args.output:args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(data+'\n',encoding='utf-8')
    print(data);raise SystemExit(bool(result['errors']))


if __name__=='__main__':main()
