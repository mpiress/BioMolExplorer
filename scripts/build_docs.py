"""Build the project's static bilingual documentation using only the standard library.

Supports the Markdown constructs used by these guides: headings, paragraphs,
lists, tables, fenced code, emphasis, links and the architecture Mermaid graph.
Markdown remains the source; do not edit generated HTML pages directly.
"""
import html
import json
import os
from pathlib import Path
import re
import unicodedata
from urllib.parse import urlsplit, urlunsplit

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / 'docs'
GUIDES = ('installation', 'user_manual', 'frontend', 'backend_usage', 'architecture', 'projects', 'pipeline_validation', 'chimera_migration', 'dms_migration', 'retrieval', 'redocking_configuration', 'logging', 'molecular_viewer', 'admet_research')
LABELS = {
    'en': {'language':'English','other':'Português','home':'Platform overview','docs':'Documentation',
           'source':'Markdown source','contents':'On this page','diagram':'Application architecture',
           'diagram_source':'Mermaid source','intro':'Choose your path into BioMolExplorer.',
           'description':'Guides for using the workspace, running scientific operations and extending the platform.',
           'titles':['Installation and configuration','User manual','Flet workspace','Backend usage','Architecture and technical review','Projects and versions','Pipeline validation','Molecular preparation with Chimera','Native DMS port and validation','Flexible information retrieval','Redocking configuration','Logs and diagnostics','Molecular viewer and 3D interactions','Hypothesis-driven ADMET'],
           'summaries':['Download from GitHub, install Chimera 1.17 and DOCK6 6.11, and check your environment before starting.',
                        'Detailed walkthrough from language selection and your first study to results and migration.',
                        'Accounts, private projects, sharing, flexible pipelines and your own files.',
                        'Scientific environment, CLI, job services, operation parameters and outputs.',
                        'Code structure, contracts, execution lifecycle, verification and limitations.',
                        'Project folders, migration, history, rollback and multiple validated inputs.',
                        'Stage contracts, connection matrix, regression tests and verification limits.',
                        'Active preparation entry points, Chimera settings, output formats and diagnostics.',
                        'Native SES generation and comparisons with the original UCSF C algorithm.',
                        'PDB search criteria, direct ChEMBL searches, optional filters and query reports.',
                        'Explicit pairs, shared chain, cofactors, preparation, RMSD tables, downloads and 3D inspection.',
                        'Correlated events, failure codes, per-job summaries and filtered log reports.',
                        'Pose/receptor overlays, independent styles, ligand hydrogens, colored interaction traces, residue labels and hover identification.',
                        'Research profiles, RDKit methods, optional ADMET-AI setup, EGG interpretation and scientific limits.'],
           'read':'Read guide','start':'First installation? Download the project and configure the required tools before starting.',
           'footer':'Documentation generated from the project Markdown sources. MIT license.'},
    'pt': {'language':'Português','other':'English','home':'Apresentação da plataforma','docs':'Documentação',
           'source':'Fonte Markdown','contents':'Nesta página','diagram':'Arquitetura da aplicação',
           'diagram_source':'Fonte Mermaid','intro':'Escolha seu caminho no BioMolExplorer.',
           'description':'Guias para usar o workspace, executar operações científicas e estender a plataforma.',
           'titles':['Instalação e configuração','Manual do usuário','Workspace Flet','Uso do backend','Arquitetura e revisão técnica','Projetos e versões','Validação do pipeline','Preparação molecular com Chimera','Porte nativo DMS e validação','Recuperação flexível da informação','Configuração do redocking','Logs e diagnóstico','Visualizador molecular e interações 3D','ADMET por hipótese de pesquisa'],
           'summaries':['Download pelo GitHub, instalação de Chimera 1.17 e DOCK6 6.11 e verificação antes de iniciar.',
                        'Passo a passo do idioma e primeiro estudo aos resultados e à migração.',
                        'Contas, projetos privados, compartilhamento, pipelines flexíveis e arquivos próprios.',
                        'Ambiente científico, CLI, serviços de tarefas, parâmetros e resultados das operações.',
                        'Organização do código, contratos, ciclo de execução, verificações e limites.',
                        'Pastas, migração, histórico, restauração e várias entradas validadas.',
                        'Contratos das etapas, matriz de conexões, regressões e limites de verificação.',
                        'Preparação ativa, configurações Chimera, formatos de saída e diagnóstico.',
                        'Geração SES nativa e comparação com o algoritmo C original da UCSF.',
                        'Critérios PDB, busca direta ChEMBL, filtros opcionais e relatórios das consultas.',
                        'Pares explícitos, cadeia comum, cofatores, preparação, tabela de RMSD, downloads e visualização 3D.',
                        'Eventos correlacionados, códigos de falha, resumos por job e consultas filtradas.',
                        'Comparação pose/receptor, estilos independentes, hidrogênios do ligante, traçados coloridos, nomes dos resíduos e identificação pelo mouse.',
                        'Perfis de pesquisa, métodos RDKit, instalação opcional ADMET-AI, interpretação do EGG e limites científicos.'],
           'read':'Ler guia','start':'Primeira instalação? Baixe o projeto e configure as ferramentas obrigatórias antes de iniciar.',
           'footer':'Documentação gerada a partir dos arquivos Markdown do projeto. Licença MIT.'},
}

GUIDES += ('molecular_preparation',)
LABELS['pt']['titles'].append('Preparação molecular e backends')
LABELS['pt']['summaries'].append('Preparação ativa com Chimera, opções comuns de receptor/ligante, formatos nativos e reúso verificado.')
LABELS['en']['titles'].append('Molecular preparation and backends')
LABELS['en']['summaries'].append('Active Chimera preparation, shared receptor/ligand settings, native formats and verified reuse.')

GUIDES += ('scientific_documentation',)
LABELS['pt']['titles'].append('Documentação científica e metodológica')
LABELS['pt']['summaries'].append('Equações, parâmetros, referências e limites implementados para ADMET, fingerprints, consenso, footprints, AMBER, redes e interações 3D.')
LABELS['en']['titles'].append('Scientific and methodological documentation')
LABELS['en']['summaries'].append('Implemented equations, parameters, references and limitations for ADMET, fingerprints, consensus, footprints, AMBER, networks and 3D interactions.')

GUIDES += ('docking_consensus', 'amber_score_structural_support')
LABELS['pt']['titles'].extend(['Consenso de docking: modelo matemático', 'AMBER Score: suporte estrutural'])
LABELS['pt']['summaries'].extend(['ECR por ranks, cobertura multialvo, empates e rastreabilidade estrutural.', 'Saneamento, perfis de resíduos/PTMs, parametrização, cache e limites científicos.'])
LABELS['en']['titles'].extend(['Docking consensus: mathematical model', 'AMBER Score: structural support'])
LABELS['en']['summaries'].extend(['Rank-based ECR, multi-target coverage, ties and structural traceability.', 'Sanitation, residue/PTM profiles, parameterization, caching and scientific limitations.'])

GUIDES += ('docking_engines',)
LABELS['pt']['titles'].append('Motores de docking: instalação e modos')
LABELS['pt']['summaries'].append('Vina, DOCK6 e GNINA, instalação e configuração do GNINA, CPU e GPU, escore contra docking completo, consenso híbrido e tipos de evidência.')
LABELS['en']['titles'].append('Docking engines: installation and modes')
LABELS['en']['summaries'].append('Vina, DOCK6 and GNINA, installing and configuring GNINA, CPU and GPU, scoring versus full docking, hybrid consensus and kinds of evidence.')

GUIDES += ('pose_validation',)
LABELS['pt']['titles'].append('Validação de poses: critérios físicos')
LABELS['pt']['summaries'].append('Critérios inspirados em PoseBusters, tolerâncias, referência relaxada, choque estérico, relatório e limites de interpretação.')
LABELS['en']['titles'].append('Pose validation: physical criteria')
LABELS['en']['summaries'].append('PoseBusters-inspired criteria, tolerances, relaxed reference, steric clash, report and interpretation limits.')

GUIDES += ('reuse_and_cleanup',)
LABELS['pt']['titles'].append('Reaproveitar, recalcular, limpar e migrar')
LABELS['pt']['summaries'].append('O que a próxima execução reaproveita, como pedir cálculo novo, o que pode ser apagado com segurança e projetos de outra versão ou computador.')
LABELS['en']['titles'].append('Reuse, recompute, clean up and migrate')
LABELS['en']['summaries'].append('What the next run reuses, how to ask for a fresh calculation, what can be deleted safely, and projects from another release or computer.')

GUIDES += ('block_contracts',)
LABELS['pt']['titles'].append('Declarar um bloco novo')
LABELS['pt']['summaries'].append('Portas, tipos de artefato, contrato de conteúdo, assinatura de cache, registro da decisão e identidade do processamento.')
LABELS['en']['titles'].append('Declaring a new block')
LABELS['en']['summaries'].append('Ports, artifact types, content contract, cache signature, decision record and processing identity.')

GUIDES += ('architecture_decisions',)
LABELS['pt']['titles'].append('Decisões de arquitetura (ADRs)')
LABELS['pt']['summaries'].append('Processo, modelo e índice das decisões da arquitetura de artefatos, catálogo, cache e procedência.')
LABELS['en']['titles'].append('Architecture decisions (ADRs)')
LABELS['en']['summaries'].append('Process, template and index of the decisions on artifacts, catalog, caching and provenance.')

GUIDES += ('graph_explorer',)
LABELS['pt']['titles'].append('Exploração da rede de similaridade')
LABELS['pt']['summaries'].append('Busca exata e aproximada, componentes, perfis químicos, limiares, exportações e Gephi.')
LABELS['en']['titles'].append('Similarity network explorer')
LABELS['en']['summaries'].append('Exact and approximate search, components, chemical profiles, thresholds, exports and Gephi.')

CSS = '''
:root{color-scheme:light;--ink:#172b4d;--muted:#526580;--teal:#087f74;--line:#dce5ef;--bg:#f4f7fb}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.7 system-ui,sans-serif}
a{color:var(--teal);text-underline-offset:3px}a:hover{color:#065b53}a:focus-visible,summary:focus-visible{outline:3px solid #0ea5e9;outline-offset:4px}
.top{isolation:isolate;background:#040f23;color:#e2e8f0;border-bottom:1px solid rgba(34,211,238,.18);box-shadow:0 8px 32px rgba(2,6,23,.16);padding:20px max(24px,calc((100vw - 1240px)/2));display:flex;justify-content:space-between;gap:20px;flex-wrap:wrap}
.top a{color:#cbd5e1}.top nav a{padding:6px 10px;border-radius:8px;text-decoration:none;transition:color .15s,background .15s}.top nav a:hover{color:#67e8f9;background:rgba(34,211,238,.08)}.brand{display:flex;align-items:center;text-decoration:none;flex-shrink:0}.brand img{mix-blend-mode:lighten;display:block;width:264px;max-width:65vw;height:auto;object-fit:contain}.top{align-items:center}.top nav{display:flex;gap:24px;flex-wrap:wrap}
.layout{max-width:1240px;margin:36px auto;display:grid;grid-template-columns:250px minmax(0,1fr);gap:32px;padding:0 24px}
aside{align-self:start;position:sticky;top:24px}aside a{display:block;margin:8px 0;text-decoration:none;padding:6px 12px;border-radius:8px}
aside a[aria-current=page]{background:#d9f2ed;font-weight:650}aside h2{font-size:13px;text-transform:uppercase;color:var(--muted);letter-spacing:.06em;margin-top:28px}
.toc a{font-size:14px;margin:2px 0}article{background:white;border:1px solid var(--line);border-radius:20px;padding:32px 40px;min-width:0}
h1,h2,h3{line-height:1.25;scroll-margin-top:24px}h1{font-size:clamp(28px,4vw,40px);margin-top:0}h2{font-size:25px;margin-top:40px}h3{font-size:20px}
article p,article li{overflow-wrap:anywhere}code{font: .88em/1.5 ui-monospace,monospace;background:#edf3f8;border-radius:4px;padding:2px 5px}
pre{background:#102b46;color:#e0f2fe;border-radius:12px;padding:20px;overflow:auto;font-size:14px;line-height:1.6}pre code{background:none;padding:0;color:inherit}
.table-wrap{overflow:auto;border:1px solid var(--line);border-radius:12px;margin:24px 0}table{border-collapse:collapse;width:100%;font-size:14px}th,td{padding:12px 14px;border-bottom:1px solid var(--line);text-align:left;vertical-align:top}th{background:#edf3f8}tr:last-child td{border-bottom:0}
.source{display:inline-block;font-size:14px;margin-bottom:20px}.footer{max-width:1240px;margin:36px auto;padding:0 24px;color:var(--muted);font-size:13px}
.portal{max-width:1140px;margin:64px auto;padding:0 24px}.eyebrow{font-size:13px;text-transform:uppercase;letter-spacing:.12em;font-weight:700;color:var(--teal)}
.portal h1{max-width:750px;font-size:clamp(32px,5vw,54px)}.lead{font-size:20px;color:var(--muted);max-width:780px}.cards{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:22px;margin:36px 0}
.card{border:1px solid var(--line);border-radius:18px;background:white;padding:28px;display:flex;flex-direction:column;gap:16px}.card h2{margin:0;font-size:23px}.card p{margin:0;flex:1;color:var(--muted)}.card .number{color:var(--teal);font-weight:750;font-size:14px}
.note{padding:22px 28px;background:#e0f4ef;border-radius:14px}.architecture-edges{padding:0;list-style:none;display:grid;gap:10px}.architecture-edges li{display:flex;align-items:center;gap:12px}.architecture-edges span{padding:8px 12px;background:#edf3f8;border:1px solid var(--line);border-radius:8px;font-size:14px}
details{margin:16px 0}summary{cursor:pointer;color:var(--teal)}
@media(max-width:900px){.layout{grid-template-columns:1fr}aside{position:static}.toc{display:none}aside nav{display:flex;gap:12px;flex-wrap:wrap}article{padding:24px}.cards{grid-template-columns:1fr}}
@media(max-width:480px){.layout{padding:0 12px;margin:20px auto}article{padding:20px 16px}.top{padding:16px}.brand img{width:64px;height:64px}.top nav{gap:8px}.portal{margin:36px auto}.architecture-edges li{flex-wrap:wrap}}
'''


def source_path(language, guide):
    return DOCS / ('en' if language == 'en' else '') / f'{guide}.md'


def output_path(language, guide):
    return DOCS / language / f'{guide}.html'


def href_for(url, source, output):
    if re.match(r'^(https?://|#|mailto:)', url):
        return url
    if ':' in url.split('/')[0]:
        raise ValueError(f'Unsupported link scheme: {url}')
    path, _, fragment = url.partition('#')
    destination = (source.parent / path).resolve()
    for language in LABELS:
        for guide in GUIDES:
            if destination == source_path(language, guide).resolve():
                destination = output_path(language, guide)
    if destination == DOCS / 'README.md':
        destination = DOCS / ('pt/index.html' if output.parent.name == 'pt' else 'index.html')
    return Path(os.path.relpath(destination, output.parent)).as_posix() + ('#' + fragment if fragment else '')


def inline(value, source, output):
    tokens = []

    def keep(fragment):
        tokens.append(fragment)
        return f'\x01{len(tokens)-1}\x02'

    value = re.sub(r'`([^`]+)`', lambda m: keep('<code>' + html.escape(m[1]) + '</code>'), value)
    value = re.sub(r'\[([^\]]+)\]\(([^\s)]+)\)',
                   lambda m: keep(f'<a href="{html.escape(href_for(m[2],source,output),quote=True)}">{html.escape(m[1])}</a>'), value)
    value = html.escape(value)
    value = re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', value)
    value = re.sub(r'(?<!\*)\*([^*]+)\*(?!\*)', r'<em>\1</em>', value)
    return re.sub(r'\x01(\d+)\x02', lambda m: tokens[int(m[1])], value)


def render_markdown(source, output, language):
    lines = source.read_text(encoding='utf-8').splitlines()
    fragments, toc, ids = [], [], set()
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            i += 1
            continue
        if line.startswith('```'):
            syntax = line[3:].strip()
            block = []
            i += 1
            while i < len(lines) and not lines[i].startswith('```'):
                block.append(lines[i])
                i += 1
            if i == len(lines):
                raise ValueError(f'Unclosed code fence in {source}')
            escaped = html.escape('\n'.join(block))
            if syntax == 'mermaid':
                labels = dict(re.findall(r'(\w+)\[(.*?)\]', '\n'.join(block)))
                edges = re.findall(r'^\s*(\w+)(?:\[.*?\])?\s*-->\s*(\w+)', '\n'.join(block), re.M)
                graph = ''.join(f'<li><span>{html.escape(labels.get(a,a).strip("()"))}</span><b aria-hidden="true">→</b><span>{html.escape(labels.get(b,b).strip("()"))}</span></li>' for a,b in edges)
                fragments.append(f'<figure><figcaption>{LABELS[language]["diagram"]}</figcaption><ul class="architecture-edges">{graph}</ul></figure><details><summary>{LABELS[language]["diagram_source"]}</summary><pre><code>{escaped}</code></pre></details>')
            else:
                fragments.append(f'<pre><code class="language-{html.escape(syntax)}">{escaped}</code></pre>')
            i += 1
            continue
        heading = re.match(r'^(#{1,6})\s+(.+)$', line)
        if heading:
            level, value = len(heading[1]), heading[2]
            identifier = re.sub(r'[^a-z0-9]+','-',unicodedata.normalize('NFKD',value).encode('ascii','ignore').decode().lower()).strip('-') or 'section'
            base, counter = identifier, 2
            while identifier in ids:
                identifier = f'{base}-{counter}'
                counter += 1
            ids.add(identifier)
            fragments.append(f'<h{level} id="{identifier}">{inline(value,source,output)}</h{level}>')
            if level == 2:
                toc.append((identifier,value))
            i += 1
            continue
        if line.startswith('|') and i+1 < len(lines) and re.fullmatch(r'[| :\-]+',lines[i+1]):
            header = [cell.strip() for cell in line.strip('|').split('|')]
            rows = []
            i += 2
            while i < len(lines) and lines[i].startswith('|'):
                cells = [cell.strip() for cell in lines[i].strip('|').split('|')]
                if len(cells)!=len(header):
                    raise ValueError(f'Invalid table in {source}: {lines[i]}')
                rows.append('<tr>' + ''.join(f'<td>{inline(cell,source,output)}</td>' for cell in cells) + '</tr>')
                i += 1
            fragments.append('<div class="table-wrap"><table><thead><tr>' + ''.join(f'<th scope="col">{inline(cell,source,output)}</th>' for cell in header) + '</tr></thead><tbody>' + ''.join(rows) + '</tbody></table></div>')
            continue
        item = re.match(r'^(?:- |\d+\. )(.+)$',line)
        if item:
            ordered = bool(re.match(r'^\d+\.',line))
            pattern = r'^\d+\. (.+)$' if ordered else r'^- (.+)$'
            items = []
            while i<len(lines) and (match:=re.match(pattern,lines[i])):
                items.append('<li>' + inline(match[1],source,output) + '</li>')
                i += 1
            tag = 'ol' if ordered else 'ul'
            fragments.append(f'<{tag}>' + ''.join(items) + f'</{tag}>')
            continue
        paragraph = [line.strip()]
        i += 1
        while i<len(lines) and lines[i].strip() and not re.match(r'^(#|```|\||- |\d+\. )',lines[i]):
            paragraph.append(lines[i].strip())
            i += 1
        fragments.append('<p>' + inline(' '.join(paragraph),source,output) + '</p>')
    return '\n'.join(fragments), toc


def page(title, language, content, home, portal, other):
    labels = LABELS[language]
    images = home.removesuffix('index.html') + 'imgs/'
    return f'''<!DOCTYPE html>
<!-- Generated by scripts/build_docs.py. Edit the Markdown sources instead. -->
<html lang="{'pt-BR' if language=='pt' else 'en'}"><head><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1"><meta name="description" content="{html.escape(title)} — BioMolExplorer documentation"><title>{html.escape(title)} | BioMolExplorer</title><link rel="icon" type="image/png" href="{images}new_logo.png"><link rel="stylesheet" href="{'../' if home=='../../index.html' else ''}assets/docs.css"></head>
<body><header class="top"><a class="brand" href="{home}"><picture><source media="(max-width: 480px)" srcset="{images}new_logo.png"><img src="{images}new_BioMolLogo.png" alt="BioMolExplorer" width="2172" height="724"></picture></a><nav aria-label="{'Navegação' if language=='pt' else 'Navigation'}"><a href="{home}">{labels['home']}</a><a href="{portal}">{labels['docs']}</a><a href="{other}" hreflang="{'en' if language=='pt' else 'pt-BR'}" lang="{'en' if language=='pt' else 'pt-BR'}">{labels['other']}</a></nav></header>{content}<footer class="footer">{labels['footer']}</footer></body></html>'''


def build_portal(language, output):
    """Render the designed portal from documentation-only templates/metadata."""
    assets = DOCS / 'assets'
    template = (assets / 'portal.template.html').read_text(encoding='utf-8')
    translations = json.loads((assets / 'portal-translations.json').read_text(encoding='utf-8'))
    catalog = json.loads((assets / 'portal-catalog.json').read_text(encoding='utf-8'))
    cards = {'technical': [], 'scientific': []}
    scientific_groups = {
        'admet_research': 'properties', 'scientific_documentation': 'fingerprints',
        'redocking_configuration': 'docking', 'docking_consensus': 'docking',
        'docking_engines': 'docking',
        'molecular_viewer': 'energy', 'amber_score_structural_support': 'energy',
    }
    for index, guide in enumerate(GUIDES):
        metadata = catalog[guide]
        hub = 'scientific' if guide in scientific_groups else 'technical'
        group = scientific_groups.get(guide, metadata['group'])
        if hub == 'technical' and group in ('science', 'results'):
            group = 'workflows'
        attrs = {'data-guide': guide, 'data-hub': hub, 'data-group': group,
                 'data-search': metadata['search']}
        for lang in ('pt', 'en'):
            attrs.update({f'data-title-{lang}': LABELS[lang]['titles'][index],
                          f'data-desc-{lang}': LABELS[lang]['summaries'][index],
                          f'data-link-{lang}': f'{lang}/{guide}.html'})
        attributes = ' '.join(f'{key}="{html.escape(value, quote=True)}"' for key, value in attrs.items())
        title = html.escape(LABELS[language]['titles'][index])
        description = html.escape(LABELS[language]['summaries'][index])
        category = html.escape(translations[language]['category'][group])
        cards[hub].append(f'<article class="doc-card" {attributes}>'
                     f'<div class="card-top">{metadata["icon"]}<span class="topic-number">{index+1:02d}</span></div>'
                     f'<p class="card-category">{category}</p><h3 class="card-title">{title}</h3>'
                     f'<p class="card-desc">{description}</p><div class="card-footer">'
                     f'<a class="card-link" data-i18n="openGuide" href="{language}/{guide}.html" '
                     f'lang="{"pt-BR" if language=="pt" else "en"}">{html.escape(translations[language]["openGuide"])}</a>'
                     f'<span class="language-note">{language.upper()}</span></div></article>')
    rendered = template.replace('{{TECHNICAL_CATALOG}}', ''.join(cards['technical']))
    rendered = rendered.replace('{{SCIENTIFIC_CATALOG}}', ''.join(cards['scientific']))
    rendered = rendered.replace('{{LANG}}', 'pt-BR' if language == 'pt' else 'en')
    rendered = rendered.replace('{{LANGUAGE}}', language)
    rendered = rendered.replace('{{TRANSLATIONS}}', json.dumps(translations, ensure_ascii=False).replace('</', r'<\/'))
    # Localize static HTML too: guide access also works without JavaScript.
    def translate(match):
        tag, attrs, key = match[1], match[2], match[3]
        value = translations[language].get(key)
        if not isinstance(value, str):
            return match[0]
        return f'<{tag}{attrs}>' + (value if 'data-i18n-html=' in attrs else html.escape(value)) + f'</{tag}>'
    rendered = re.sub(r'<([a-z][a-z0-9]*)([^>]*\bdata-i18n(?:-html)?="([^"]+)"[^>]*)>.*?</\1>',
                      translate, rendered, flags=re.S)
    def translate_aria(match):
        tag = match[0]
        key = re.search(r'data-i18n-aria="([^"]+)"', tag)[1]
        value = html.escape(translations[language][key], quote=True)
        return re.sub(r'aria-label="[^"]*"', lambda _: f'aria-label="{value}"', tag)
    rendered = re.sub(r'<[^>]+data-i18n-aria="[^"]+"[^>]*>', translate_aria, rendered)
    rendered = re.sub(r'<title>.*?</title>', '<title>' + ('Documentação' if language=='pt' else 'Documentation') + ' | BioMolExplorer</title>', rendered)
    rendered = re.sub(r'(<input\b[^>]*\bplaceholder=")[^"]*', lambda m: m[1] + html.escape(translations[language]['searchPlaceholder'], quote=True), rendered)
    rendered = re.sub(r'(<[^>]*\bid="results-count"[^>]*>).*?(</)', lambda m: m[1]+translations[language]['guideCount'].replace('{n}',str(len(GUIDES)))+m[2], rendered)
    rendered = re.sub(r'(<button\b[^>]*\bdata-language="(pt|en)"[^>]*>)',
                      lambda m: re.sub(r'aria-pressed="[^"]*"', f'aria-pressed="{str(m[2]==language).lower()}"', m[1]), rendered)
    # Quick-start and journey destinations follow the initial portal language.
    def quick_link(match):
        tag = match[0]
        destination = re.search(f'data-quick-{language}="([^"]+)"', tag)[1]
        return re.sub(r'\bhref="[^"]*"', f'href="{destination}"', tag)
    rendered = re.sub(r'<a\b[^>]*\bdata-quick-pt="[^"]+"[^>]*>', quick_link, rendered)
    def relative_link(match):
        prefix, value = match[1], match[2]
        url = urlsplit(value)
        if url.scheme or url.netloc or not url.path:
            return match[0]
        path = os.path.relpath(DOCS / url.path, output.parent).replace(os.sep, '/')
        return prefix + urlunsplit(('', '', path, url.query, url.fragment)) + '"'
    rendered = re.sub(r'((?:href|src|srcset|data-link-pt|data-link-en|data-quick-pt|data-quick-en)=")([^"]*)"', relative_link, rendered)
    output.write_text(rendered, encoding='utf-8')


def build():
    (DOCS/'assets').mkdir(exist_ok=True)
    (DOCS/'assets/docs.css').write_text(CSS.strip()+'\n',encoding='utf-8')
    for language, labels in LABELS.items():
        (DOCS/language).mkdir(exist_ok=True)
        for index,guide in enumerate(GUIDES):
            source, output = source_path(language,guide), output_path(language,guide)
            body, toc = render_markdown(source,output,language)
            navigation = ''.join(f'<a href="{name}.html"'+(' aria-current="page"' if name==guide else '')+f'>{labels["titles"][n]}</a>' for n,name in enumerate(GUIDES))
            contents = ''.join(f'<a href="#{identifier}">{html.escape(title)}</a>' for identifier,title in toc)
            source_link = os.path.relpath(source,output.parent)
            content = f'<main class="layout"><aside><nav aria-label="{labels["docs"]}">{navigation}</nav><div class="toc"><h2>{labels["contents"]}</h2>{contents}</div></aside><article><a class="source" href="{source_link}">{labels["source"]}</a>{body}</article></main>'
            output.write_text(page(labels['titles'][index],language,content,'../../index.html','../index.html' if language=='en' else 'index.html',f'../{"pt" if language=="en" else "en"}/{guide}.html'),encoding='utf-8')
        portal = DOCS/'index.html' if language=='en' else DOCS/'pt/index.html'
        build_portal(language, portal)
    # Root compatibility entry used by the packaged/static site. Keep it generated
    # from the same source as the language portals so search and hub behavior do
    # not drift.
    build_portal('pt', ROOT/'index_doc.html')
    print(f'Built {len(GUIDES)*len(LABELS)} documentation pages and {len(LABELS)+1} portal entries.')


if __name__=='__main__':
    build()
