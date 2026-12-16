"""The compound card of an ADMET result, grouped and attributed (#109).

Every line states what the value is, in which unit, by which method and from
where, and says *not provided* when the column is absent.  The legend at the
top is the contextual help the issue asks for: it separates a computed
descriptor from a local heuristic, a trained model and experimental evidence,
which this project does not produce at all.

The strings that come from an artifact -- a method recorded in the row, an
endpoint name from the provider's metadata, a limitation of the report -- are
rendered through ``verbatim`` so they reach the reader as the run wrote them.
"""
import flet as ft

from biomolexplorer.admet_card import (DISPLAY, NOTICES, NOT_ASSESSED,
                                       NOT_AVAILABLE, NOT_PROVIDED, ORIGINS, card)
from .localization import verbatim

MUTED = '#64748B'
WARN = '#B45309'
ACCENT = '#2552E8'
MISSING = 'não fornecido'
TITLES = {'identity': 'Identidade e estrutura',
          'physchem': 'Propriedades físico-químicas calculadas',
          'barriers': 'Heurísticas de barreira desta análise',
          'criteria': 'Critérios de triagem e motivos',
          'alerts': 'Alertas estruturais por catálogo',
          'ml': 'Endpoints de modelos treinados',
          'other': 'Colunas do arquivo submetido'}
HELP = [('Descritor calculado', 'Número obtido da estrutura submetida por uma fórmula determinística do RDKit.'),
        ('Heurística deste projeto', 'Regra ou elipse definida aqui como hipótese de triagem; não é modelo validado nem medida.'),
        ('Modelo treinado', 'Saída bruta de um classificador ajustado a dados públicos; sem limiar aplicado e sem domínio de aplicação verificado.'),
        ('Evidência experimental', 'Medida de ensaio. O BioMolExplorer não produz nenhuma: nada nesta ficha é resultado experimental.')]
STATES = {NOT_ASSESSED: 'não avaliado', NOT_PROVIDED: 'não fornecido', NOT_AVAILABLE: 'não disponível'}


def state(value):
    """A recorded availability word, or the value itself when it is one."""
    return STATES.get(value, value)


def heading(text, size=15):
    return ft.Text(text, size=size, weight=ft.FontWeight.W_600)


def note(text, color=MUTED, size=11):
    return ft.Text(text, size=size, color=color)


def title(item):
    """Label and unit as separate labels, so each is translated on its own.

    Joining them into one string would leave the pair outside every catalog and
    show a Portuguese label in the English interface.
    """
    name = ft.Text(item['label'], size=11, color=MUTED)
    parts = [verbatim(name) if item['verbatim_label'] else name]
    if item['unit']:
        unit = ft.Text(item['unit'], size=11, color=MUTED)
        parts += [ft.Text(' · ', size=11, color=MUTED), verbatim(unit) if item['verbatim_label'] else unit]
    return ft.Row(parts, spacing=0, wrap=True)


def line(item):
    """One attributed value: label and unit, the value, then method and origin."""
    value = verbatim(ft.Text(item['text'], size=13, selectable=True)) if item['available'] \
        else ft.Text(MISSING, size=13, color=WARN, italic=True)
    rows = [title(item), value,
            note(ORIGINS.get(item['origin'], item['origin']),
                 color=WARN if item['origin'] == DISPLAY else MUTED)]
    if item['method']:
        rows.append(verbatim(note(item['method'], size=11)) if item['verbatim_method'] else note(item['method'], size=11))
    if item['note']:
        rows.append(note(item['note'], color=WARN))
    return ft.Column(rows, spacing=3)


def legend():
    body = [ft.Column([ft.Text(name, size=12, weight=ft.FontWeight.W_600), note(text)], spacing=2)
            for name, text in HELP]
    return ft.ExpansionTile(title=ft.Text('O que cada origem significa', size=13),
                            controls=[ft.Container(ft.Column(body, spacing=10), padding=16)])


def recorded(template, value, phrases):
    """One attributed line: a whole phrase for a recorded state, a pattern for
    content. ``phrases`` holds the complete sentence of each state this project
    writes itself, so that word is translated; anything else is a string the run
    recorded, and goes through the ``{0}`` slot, which keeps it as written."""
    if value in phrases:
        return note(phrases[value], color=WARN)
    return verbatim(note(template.replace('{0}', str(value)), color=WARN))


DOMAIN = {NOT_ASSESSED: 'Domínio de aplicação: não avaliado'}
UNCERTAINTY = {NOT_PROVIDED: 'Incerteza: não fornecido'}


def provider_block(provider):
    """Who produced the predictions, and what was explicitly not assessed."""
    rows = [heading('Procedência das predições'),
            note('Origem das predições: ' + state(provider['name'])) if provider['name'] == NOT_AVAILABLE
            else verbatim(note('Origem das predições: ' + str(provider['name']))),
            note('Versão: ' + state(provider['version'])) if provider['version'] == NOT_AVAILABLE
            else verbatim(note('Versão: ' + str(provider['version']))),
            recorded('Domínio de aplicação: {0}', provider['domain_assessment'], DOMAIN),
            recorded('Incerteza: {0}', provider['uncertainty'], UNCERTAINTY)]
    if provider['interpretation']:
        rows.append(verbatim(note(provider['interpretation'])))
    return ft.Column(rows, spacing=4)


def barriers_block(entries, warnings):
    """The barrier heuristics with the warnings that bound them."""
    rows = [line(item) for item in entries]
    if warnings:
        rows.append(note('Avisos sobre a estrutura submetida, que limitam as heurísticas acima:', color=WARN, size=12))
        rows.extend(verbatim(note('• ' + text, color=WARN)) for text in warnings)
    return rows


def criteria_block(entries, reasons, selected):
    rows = [line(item) for item in entries if item['key'] != 'ADMET_reasons']
    if selected is None:
        rows.append(note('Seleção não registrada nesta linha: nada é concluído a partir da ausência.', color=WARN))
    if reasons:
        rows.append(note('Critérios não atendidos:', size=12))
        rows.extend(verbatim(note('• ' + text)) for text in reasons)
    elif selected is True:
        rows.append(note('Nenhum critério da hipótese configurada foi violado por este composto.'))
    return rows


def alerts_block(entries, alerts):
    rows = [line(item) for item in entries]
    if not alerts:
        rows.append(note('Nenhuma correspondência nos catálogos avaliados. Isso não atesta ausência de toxicidade.'))
    for alert in alerts:
        rows.append(ft.Column([verbatim(ft.Text(alert['catalog'], size=12, weight=ft.FontWeight.W_600)),
                               note(alert['description'] or 'Descrição do catálogo indisponível nesta versão.'),
                               *[verbatim(note('• ' + text)) for text in alert['matches']],
                               *([] if alert['matches'] else [note('Correspondência registrada sem descrição.', color=WARN)])],
                              spacing=3))
    return rows


def ml_block(groups):
    """Trained-model endpoints, grouped by the category of their metadata."""
    if not groups:
        return [note('Esta análise não traz colunas de modelos treinados. As propriedades acima vêm de descritores e heurísticas locais.')]
    rows = []
    for group in groups:
        name = 'Categoria não declarada' if group['category'] == NOT_AVAILABLE else group['category']
        rows.append(verbatim(ft.Text(name, size=13, weight=ft.FontWeight.W_600))
                    if group['category'] != NOT_AVAILABLE else ft.Text(name, size=13, weight=ft.FontWeight.W_600))
        for item in group['entries']:
            definition = item['endpoint']
            rows.append(line(item))
            if not definition['defined']:
                rows.append(note('Definição do endpoint indisponível: nome bruto do modelo, sem tarefa, espécie nem unidade declaradas.', color=WARN))
                continue
            if definition['task_type']:
                rows.append(verbatim(note('Tarefa do modelo: ' + definition['task_type'])))
            if definition['species']:
                rows.append(verbatim(note('Espécie dos dados de treino: ' + definition['species'])))
            if definition['url']:
                rows.append(verbatim(note(definition['url'])))
    return rows


def controls(properties, report=None):
    """The compound card of one ADMET row, as a list of controls."""
    model = card(properties, report)
    sections = model['sections']
    blocks = [legend()]
    for key in ('identity', 'physchem'):
        if sections[key]:
            blocks.append(heading(TITLES[key]))
            blocks.extend(line(item) for item in sections[key])
    if sections['barriers'] or model['warnings']:
        blocks.append(heading(TITLES['barriers']))
        blocks.extend(barriers_block(sections['barriers'], model['warnings']))
    if sections['criteria'] or model['reasons']:
        blocks.append(heading(TITLES['criteria']))
        blocks.extend(criteria_block(sections['criteria'], model['reasons'], model['selected']))
    if sections['alerts'] or model['alerts']:
        blocks.append(heading(TITLES['alerts']))
        blocks.extend(alerts_block(sections['alerts'], model['alerts']))
    blocks.append(heading(TITLES['ml']))
    blocks.extend(ml_block(model['ml']))
    blocks.append(provider_block(model['provider']))
    for key in model['notices']:
        blocks.append(note(NOTICES[key], color=WARN))
    if model['unavailable']:
        blocks.append(note('Endpoints que exigem modelo treinado e não foram avaliados nesta análise:', size=12))
        blocks.append(verbatim(note(', '.join(str(name) for name in model['unavailable']))))
    if model['limitations']:
        blocks.append(note('Limitações declaradas pela análise:', size=12))
        blocks.extend(verbatim(note('• ' + str(text))) for text in model['limitations'])
    if sections['other']:
        blocks.append(ft.ExpansionTile(title=ft.Text(TITLES['other'], size=13),
                                       subtitle=ft.Text('Valores copiados do arquivo, sem recálculo', size=11, color=MUTED),
                                       controls=[ft.Container(ft.Column([line(item) for item in sections['other']], spacing=10), padding=16)]))
    return blocks
