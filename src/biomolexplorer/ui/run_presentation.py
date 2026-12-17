"""Presentation of run outcomes; result loading remains lazy and authorized."""
import flet as ft
from .run_progress import elapsed,ACTIVE
from biomolexplorer.i18n import RuntimeMessages
from .localization import runtime_message,verbatim

STATES={
    'historical':('#64748B','#F1F5F9',ft.Icons.HISTORY),
    'cleared':('#64748B','#F1F5F9',ft.Icons.DELETE_SWEEP_OUTLINED),
    'succeeded':('#15803D','#F0FDF4',ft.Icons.CHECK_CIRCLE_OUTLINE),
    'failed':('#B91C1C','#FEF2F2',ft.Icons.ERROR_OUTLINE),
    'running':('#2563EB','#EFF6FF',ft.Icons.PLAY_CIRCLE_OUTLINE),
    'awaiting_input':('#B45309','#FFFBEB',ft.Icons.EDIT_OUTLINED),
    'paused':('#64748B','#F1F5F9',ft.Icons.PAUSE_CIRCLE_OUTLINE),
    'queued':('#2563EB','#EFF6FF',ft.Icons.SCHEDULE),
    'skipped':('#B45309','#FFFBEB',ft.Icons.SKIP_NEXT),
    'cancelled':('#64748B','#F1F5F9',ft.Icons.STOP_CIRCLE_OUTLINED),
    'interrupted':('#64748B','#F1F5F9',ft.Icons.PAUSE_CIRCLE_OUTLINE),
}


def result_state(stage):
    """Execution history is distinct from currently available results."""
    if stage.get('outputs_removed') and not stage.get('artifacts'):
        return 'removed','Resultados excluídos · execute o bloco para gerar novamente'
    if stage.get('results_stale'):
        return 'removed','Resultados desatualizados · execute o bloco para atualizar'
    return stage['status'],('Reaproveitado' if stage.get('reused') else
        'Resultados fornecidos' if stage.get('provided') else LABELS[stage['status']])


def state_icon(status):
    color,background,icon=STATES.get(status,STATES['interrupted'])
    return ft.Container(ft.Icon(icon,size=22,color=color),width=38,height=38,
        alignment=ft.Alignment.CENTER,bgcolor=background,border_radius=12)


def outcome_overview(run,actions,language='pt'):
    messages=RuntimeMessages(language)
    stages=run['stages']
    cleared=any(s.get('outputs_removed') for s in stages) and all(s.get('outputs_removed') or s.get('provided') or s.get('operation')=='import_results' for s in stages)
    paused=run['status']=='awaiting_input' and any(s.get('pause_reason')=='user' for s in stages)
    display_status='paused' if paused else 'cleared' if cleared and run['status'] not in ACTIVE else run['status']
    color,background,_=STATES.get(display_status,STATES['interrupted'])
    completed=sum(s['status']=='succeeded' and not any(s.get(key) for key in ('outputs_removed','results_stale','dependency_obsolete')) for s in stages)
    total=sum(s.get('configuration',{}).get('enabled',True) for s in stages)
    # Manifests are historical; the metric describes files still available now.
    from pathlib import Path
    files=sum(Path(p).is_file() for p in {str(p) for s in stages
        if not s.get('results_stale') and not s.get('dependency_obsolete')
        for p in s.get('artifacts',[])})
    reused=sum(s['status']=='succeeded' and not any(s.get(key) for key in ('outputs_removed','results_stale','dependency_obsolete')) and bool(s.get('reused')) for s in stages)
    overview='run.overview.'+('paused' if paused else 'cleared' if display_status=='cleared' else 'succeeded' if run['status']=='succeeded' else 'active' if run['status'] in ACTIVE else 'stopped')
    # The counts and the duration are measurements; the words around them are
    # worker messages, and each keeps its key so that a reader who changes
    # language reads this card in the language chosen, not in the one it was
    # built in.
    metrics=[('run.metric.completed',f'{completed} / {total}'),('run.metric.files',str(files)),
        ('run.metric.reused',str(reused))]
    if run['status'] not in ACTIVE:
        metrics.append(('run.metric.duration',elapsed(run['created'],run['updated'])))
    cards=[ft.Container(col={'xs':6,'lg':3},padding=12,bgcolor='#FFFFFF',border_radius=10,
        border=ft.Border.all(1,'#E2E8F0'),content=ft.Column([
            verbatim(ft.Text(value,size=21,weight=ft.FontWeight.W_600,color='#172B4D')),
            runtime_message(ft.Text(messages(key),size=12,color='#64748B'),key)],spacing=3)) for key,value in metrics]
    return ft.Container(padding=18,bgcolor=background,border_radius=14,content=ft.Column([
        ft.Row([state_icon(display_status),ft.Column([
            runtime_message(ft.Text(messages('run.status.'+display_status),size=22,weight=ft.FontWeight.W_600,color=color),'run.status.'+display_status),
            runtime_message(ft.Text(messages(overview),size=13,color='#64748B'),overview)],expand=True,spacing=4)],spacing=12),
        ft.ResponsiveRow(cards,spacing=10,run_spacing=10),
        *([ft.Row(actions,wrap=True,spacing=10)] if actions else [])],spacing=16))
