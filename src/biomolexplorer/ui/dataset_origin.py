"""Visible source identity shared by the ADMET and molecular graph dashboards."""
import flet as ft
from .localization import verbatim


def _member_row(member, on_remove, removable):
    """One included file: its colour in the plot, its lineage and its removal."""
    async def remove(event, path=member['path']):
        await on_remove(path)
    label=ft.Column([verbatim(ft.Text(member['label'],size=13,color='#172B4D')),
        verbatim(ft.Text(member.get('source_trace') or member.get('origin') or '',size=11,color='#64748B'))],spacing=2,expand=True)
    return ft.Row([ft.Container(width=12,height=12,bgcolor=member['color'],border_radius=6,
            border=ft.Border.all(1,'#FFFFFF'),tooltip=member['label']),label,
        ft.Text(f"{member['compounds']} compostos",size=12,color='#475569'),
        ft.IconButton(icon=ft.Icons.DELETE_OUTLINE,icon_color='#B91C1C',tooltip='Remover este arquivo da visualização',
            disabled=not removable or on_remove is None,on_click=remove)],
        spacing=10,vertical_alignment=ft.CrossAxisAlignment.CENTER)


def origin_header(model,on_remove=None):
    origin=model.get('dataset_origin')
    members=(model.get('composition') or {}).get('members') or []
    composed=len(members)>1
    if not origin and not members:return []
    controls=[ft.Text('Origem dos dados',size=12,color='#475569')]
    if composed:
        # The lineage of the first file does not describe the composition; each
        # included file states its own below.
        controls.append(ft.Text(f'Composição de {len(members)} análises ADMET',
            size=18,weight=ft.FontWeight.W_600,color='#172B4D'))
    elif origin:
        controls.append(verbatim(ft.Text(origin['source_label'],size=18,weight=ft.FontWeight.W_600,color='#172B4D')))
        controls.append(verbatim(ft.Text(origin['origin'],size=12,color='#475569')))
        controls.append(ft.ExpansionTile(title=ft.Text('Arquivo e caminho no pipeline',size=12),
            controls=[verbatim(ft.Text(origin.get('source_trace') or origin.get('display_name',''),
                size=12,selectable=True))],dense=True))
    if members:
        controls.append(ft.Text('Arquivos incluídos nesta visualização',size=12,color='#475569'))
        controls.extend(_member_row(member,on_remove,len(members)>1) for member in members)
        shared=(model.get('composition') or {}).get('shared') or 0
        split=(model.get('composition') or {}).get('split') or []
        if composed and shared:
            controls.append(ft.Text(f'{shared} compostos estão em mais de um arquivo incluído; seu contorno é escuro.',size=11,color='#475569'))
        if composed and split:
            controls.append(ft.Text(f'{len(split)} compostos têm descritores diferentes entre os arquivos incluídos e permanecem separados, identificados pelo nome do conjunto.',size=11,color='#B45309'))
    return [ft.Container(padding=16,bgcolor='#EFF6FF',border_radius=12,content=ft.Column(controls,spacing=6))]
