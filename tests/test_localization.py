"""Language belongs to the UI session; scientific and user data stay unchanged."""
import asyncio
import copy
import unittest
from types import SimpleNamespace

import flet as ft
import flet.canvas as canvas
from biomolexplorer.catalog import LABELS,TITLES
from biomolexplorer.ui.app import WorkspaceUI
from biomolexplorer.ui.localization import LocalizedPage,Translator,verbatim


class Page:
    def __init__(self):
        self.controls=[];self.dialogs=[];self.width=1200;self.height=900;self.web=False
    def add(self,*controls):self.controls.extend(controls)
    def update(self,*controls):pass
    def show_dialog(self,dialog):dialog.open=True;self.dialogs.append(dialog)
    def pop_dialog(self):return self.dialogs.pop() if self.dialogs else None


def walk(root):
    if isinstance(root,(list,tuple)):
        for item in root:yield from walk(item)
        return
    if root is None or isinstance(root,(str,int,float,bool)):return
    yield root
    for name in LocalizedPage._children:yield from walk(getattr(root,name,None))


class LocalizationTests(unittest.TestCase):
    def test_frozen_component_controls_do_not_abort_graph_and_chart_updates(self):
        page=LocalizedPage(Page(),'en')
        frozen=ft.Text('Concluído')
        frozen._frozen=True
        shape=canvas.Text(1,2,'Componente 2');shape._frozen=True
        status=ft.Text('Aguardando')
        page.add(ft.Column([frozen,status,canvas.Canvas(shapes=[shape])]))
        page.update()
        self.assertEqual(frozen.value,'Concluído')
        self.assertEqual(shape.value,'Componente 2')
        self.assertEqual(status.value,'Queued')
        page.set_language('pt');page.update()
        self.assertEqual(status.value,'Aguardando')
        self.assertTrue(hasattr(frozen,'_frozen'))

    def test_stage_catalog_and_parameter_labels_have_english_translations(self):
        translate=Translator('en')
        for title,description,category in TITLES.values():
            self.assertNotEqual(translate(title),title)
            self.assertNotEqual(translate(description),description)
        for name,label in LABELS.items():
            if name not in ('morgan','maccs'):
                self.assertNotEqual(translate(label),label,(name,label))
        self.assertEqual(translate('Emitir relatório experimental reprodutível'),
                         'Generate reproducible experimental report')

    def test_dynamic_messages_preserve_identifiers_and_filenames(self):
        translate=Translator('en')
        self.assertEqual(translate('Convite para Novo projeto'),'Invitation to Novo projeto')
        self.assertEqual(translate('Baixar compounds com espaço.csv'),'Download compounds com espaço.csv')
        self.assertEqual(translate('3 arquivos · Página 2'),'3 files · Page 2')
        self.assertEqual(translate('Etapa atual: Meu alvo\nProcessando os dados…'),
                         'Current stage: Meu alvo\nProcessing data…')
        self.assertEqual(
            translate('Saída científica: prepared_receptors · disponível após executar o bloco produtor'),
            'Scientific output: prepared_receptors · available after running the producer block')
        self.assertEqual(
            translate('Selecione os resultados científicos que serão usados em “Meu alvo”. A execução continuará após sua confirmação.'),
            'Select the scientific results to be used in “Meu alvo”. The run will continue after your confirmation.')

    def test_file_validation_translates_contract_and_retains_filename(self):
        from biomolexplorer.input_validation import contract
        message='Novo projeto.csv: Selecione um arquivo CSV.\nPadrão esperado: '+contract('compounds')
        translated=Translator('en')(message)
        self.assertTrue(translated.startswith('Novo projeto.csv: Select a CSV file.'))
        self.assertIn('Expected format: UTF-8 CSV',translated)
        self.assertNotIn('Também aceitamos',translated)

    def test_controls_translate_and_updates_do_not_change_parameters_or_user_content(self):
        page=LocalizedPage(Page(),'en')
        field=ft.TextField(label='Nome do projeto',value='Novo projeto',error='Informe a pasta do projeto.')
        dropdown=ft.Dropdown(label='Como processar os arquivos selecionados?',value='individual',
            options=[ft.DropdownOption(key='individual',text='Processar individualmente')])
        name=verbatim(ft.Text('Novo projeto'))
        status=ft.Text('Aguardando')
        picture=canvas.Canvas(shapes=[canvas.Text(1,2,'Componente 2')])
        original=copy.deepcopy((field.value,dropdown.value,dropdown.options[0].key))
        page.add(ft.Column([field,dropdown,name,status,picture]))
        self.assertEqual(field.label,'Project name');self.assertEqual(field.error,'Enter the project folder.')
        self.assertEqual(name.value,'Novo projeto');self.assertEqual(status.value,'Queued')
        self.assertEqual(picture.shapes[0].value,'Component 2')
        self.assertEqual((field.value,dropdown.value,dropdown.options[0].key),original)
        status.value='Concluído';page.update()
        self.assertEqual(status.value,'Completed')
        page.set_language('pt');page.update()
        self.assertEqual(field.label,'Nome do projeto');self.assertEqual(status.value,'Concluído')
        self.assertEqual(dropdown.options[0].text,'Processar individualmente')

    def test_language_is_independent_between_simultaneous_sessions_and_dialogs(self):
        english,portuguese=LocalizedPage(Page(),'en'),LocalizedPage(Page(),'pt')
        a,b=ft.AlertDialog(title=ft.Text('Novo projeto')),ft.AlertDialog(title=ft.Text('Novo projeto'))
        english.show_dialog(a);portuguese.show_dialog(b)
        self.assertEqual(a.title.value,'New project');self.assertEqual(b.title.value,'Novo projeto')
        portuguese.set_language('en');portuguese.update()
        english.set_language('pt');english.update()
        self.assertEqual(a.title.value,'Novo projeto');self.assertEqual(b.title.value,'New project')

    def test_login_language_switch_keeps_registration_fields(self):
        page=Page();ui=WorkspaceUI(page,SimpleNamespace(),SimpleNamespace(),language='pt')
        ui.show_login(True)
        controls=list(walk(page.controls))
        for hint,value in [('Seu nome','Novo projeto'),('Usuário ou e-mail','someone@example.org'),('Senha','secret-password'),('Confirme a senha','secret-password')]:
            next(c for c in controls if isinstance(c,ft.TextField) and c.hint_text==hint).value=value
        language=next(c for c in controls if isinstance(c,ft.PopupMenuButton))
        english=next(item for item in language.items if item.data=='en')
        asyncio.run(english.on_click(SimpleNamespace(control=english)))
        controls=list(walk(page.controls))
        for hint,value in [('Your name','Novo projeto'),('Username or email','someone@example.org'),('Password','secret-password'),('Confirm password','secret-password')]:
            self.assertEqual(next(c for c in controls if isinstance(c,ft.TextField) and c.hint_text==hint).value,value)
        self.assertTrue(any(isinstance(c,ft.Button) and c.content=='Create account' for c in controls))
        self.assertEqual(ui.language,'en');self.assertIsNone(ui.token)

    def test_authentication_errors_are_translated_without_changing_backend(self):
        def login(*args):raise ValueError('E-mail ou senha inválidos.')
        page=Page();ui=WorkspaceUI(page,SimpleNamespace(login=login),SimpleNamespace(),language='en')
        async def call(function,*args,**kwargs):return function(*args,**kwargs)
        ui.call=call
        ui.show_login()
        button=next(c for c in walk(page.controls) if isinstance(c,ft.Button) and c.content=='Sign in to workspace')
        asyncio.run(button.on_click(None))
        self.assertTrue(any(isinstance(c,ft.Text) and c.value=='Invalid email or password.' for c in walk(page.controls)))


class LocalizationCoverageTests(unittest.TestCase):
    def test_every_guided_form_translates_without_changing_configuration(self):
        import re
        from biomolexplorer.catalog import new_stage
        from biomolexplorer.ui.guided import GuidedForm
        stages=[new_stage(operation) for operation in TITLES]
        ui=SimpleNamespace(current={'pipeline':stages},service=SimpleNamespace(dock6_path=None),page=LocalizedPage(Page(),'en'))
        for stage in stages:
            if stage['operation']=='redocking':stage['parameters']['pdb_codes']=[['1ABC','LIG',1,'A']]
            with self.subTest(operation=stage['operation']):
                form=GuidedForm(ui,stage,[],True)
                original=form.read()
                layout=form.layout()
                ui.page.localize(layout)
                self.assertEqual(form.read(),original)
                # Audit what the user can actually see. Specialized layouts
                # (notably redocking) intentionally replace the generic form.
                for control in walk(layout):
                    if getattr(control,'_biomol_verbatim',False) is True:continue
                    for attr in LocalizedPage._labels+ (('value',) if isinstance(control,ft.Text) else ('text',) if isinstance(control,ft.DropdownOption) else ('content',) if isinstance(control,(ft.Button,ft.TextButton)) else ()):
                        value=getattr(control,attr,None)
                        if isinstance(value,str):self.assertFalse(re.search(r'[ãõçáéíóúêô]',value),value)

    def test_nested_worker_errors_translate_and_keep_user_titles(self):
        message='O bloco “Novo projeto” precisa de ajustes: ValueError: Selecione pelo menos um par receptor / ligante e sua cadeia na aba Input Data.'
        rendered=Translator('en')(message)
        self.assertIn('Block “Novo projeto” needs adjustments:',rendered)
        self.assertIn('Select at least one receptor / ligand pair',rendered)
        self.assertNotIn('Selecione',rendered)
        message='Arquivo 1 (4M0E): ValueError: Cofator não encontrado no PDB 4M0E: FAD'
        self.assertEqual(Translator('en')(message),'File 1 (4M0E): ValueError: Cofactor not found in PDB 4M0E: FAD')
        self.assertEqual(Translator('pt')('ValueError: radius must be a non-negative integer'),'ValueError: radius deve ser um inteiro não negativo')

    def test_literal_validation_messages_have_translations_in_both_directions(self):
        import ast,re
        from pathlib import Path
        from biomolexplorer.ui.localization import catalogs
        phrases,_=catalogs()
        known_english=set(phrases.values())
        for path in (Path(__file__).parents[1]/'src').rglob('*.py'):
            for node in ast.walk(ast.parse(path.read_text())):
                if not isinstance(node,ast.Raise) or not isinstance(node.exc,ast.Call) or not node.exc.args:continue
                argument=node.exc.args[0]
                if isinstance(argument,ast.Constant) and isinstance(argument.value,str):
                    message=argument.value
                    portuguese=bool(re.search(
                        r'[ãõçáéíóúêô]|\b(?:deve|inválid[ao]|selecione|escolha|execução|artefato|dinâmica|átomos?|cargas?|não|antes|arquivo|porta|origem|bloco)\b',
                        message,re.IGNORECASE))
                    if portuguese:
                        self.assertNotEqual(Translator('en')(message),message,
                            f'{path.name}:{node.lineno}: {message}')
                    elif message in known_english:
                        self.assertNotEqual(Translator('pt')(message),message,
                            f'{path.name}:{node.lineno}: {message}')


    def test_run_outcome_card_follows_a_language_change_after_the_run(self):
        """The card is written by the worker's catalog, not by the phrases.

        Its words are rendered from message keys and then protected from
        translation, because the catalogs of phrases do not carry them. The
        protection used to freeze the card in the language of the session that
        built it: the reader changed language and went on reading "Concluído"
        beside an English screen. The keys now travel with the controls, so the
        card is written again, while the counts and the duration it reports are
        measurements and stay as measured.
        """
        from biomolexplorer.ui.run_presentation import outcome_overview
        run=dict(stages=[dict(status='succeeded',configuration=dict(enabled=True),artifacts=[])],
                 status='succeeded',created=0,updated=97)
        page=LocalizedPage(Page(),'pt')
        page.add(outcome_overview(run,[],language='pt'))
        shown=lambda:[c.value for c in walk(page.controls) if isinstance(c,ft.Text)]
        self.assertIn('Concluído',shown());self.assertIn('Etapas concluídas',shown())
        measurements=[value for value in shown() if value in ('1 / 1','0','00:01:37')]
        page.set_language('en');page.update()
        self.assertIn('Completed',shown());self.assertIn('Completed stages',shown())
        self.assertIn('Explore each stage’s results below.',shown())
        for word in ('Concluído','Etapas concluídas','Arquivos registrados','Etapas reaproveitadas','Duração'):
            self.assertNotIn(word,shown())
        self.assertEqual([value for value in shown() if value in ('1 / 1','0','00:01:37')],measurements)
        page.set_language('pt');page.update()
        self.assertIn('Concluído',shown());self.assertIn('Duração',shown())

    def test_composed_stage_status_follows_a_language_change_part_by_part(self):
        """A stage states its outcome with several parts, of two kinds.

        The outcome itself comes from the worker's catalog, and what qualifies
        it is a phrase of ours. Both must answer to the reader's language, and
        the separator between them must survive it.
        """
        from biomolexplorer.ui.localization import Message,runtime_message
        label=runtime_message(ft.Text(),'pt',Message('run.status.succeeded'),' · ',
                              'Há processamento pendente para as novas entradas.',
                              Message('run.stage.excluded',count=7))
        page=LocalizedPage(Page(),'pt')
        page.add(ft.Column([label]))
        self.assertIn('Concluído · Há processamento pendente para as novas entradas.',label.value)
        self.assertIn('7',label.value)
        page.set_language('en');page.update()
        self.assertTrue(label.value.startswith('Completed · '),label.value)
        self.assertNotIn('Há processamento',label.value)
        self.assertIn('7',label.value)

    def test_block_inputs_name_the_reader_files_and_our_own_words_apart(self):
        """What a block reports as its inputs is written by two hands.

        The name of a file, the identifier of a block and a name the reader
        chose are theirs; the name the catalog gave a block and the mark of an
        automatic selection are ours. Joined into one sentence they landed in
        an interpolation slot, which is preserved as written, so the whole line
        stayed in the language it was built in. Each part is written on its own
        now, by its own rule.
        """
        from biomolexplorer.bindings import input_label_parts,input_labels
        from biomolexplorer.ui.localization import render_message
        stage=dict(bindings={'data':{'sources':[{'stage':'f2de30c6aaaa','selector':'AChE_set_A.csv'},
                                                {'stage':'f2de30c6aaaa'}]}})
        catalog=[dict(id='f2de30c6aaaa',name='Importar meus arquivos')]
        parts=input_label_parts(stage,[],{},catalog)
        # The flat label other readers of this function rely on is unchanged.
        self.assertEqual(input_labels(stage,[],{},catalog),
                         [''.join(label) for label in parts])
        self.assertEqual([render_message(label,'en') for label in parts],
                         ['Import my files · f2de30c6 → AChE_set_A.csv',
                          'Import my files · f2de30c6 → Automatic selection'])
        self.assertEqual([render_message(label,'pt') for label in parts],
                         ['Importar meus arquivos · f2de30c6 → AChE_set_A.csv',
                          'Importar meus arquivos · f2de30c6 → Seleção automática'])
        # A block the reader renamed keeps the name they wrote.
        renamed=input_label_parts(stage,[],{},[dict(id='f2de30c6aaaa',name='Meu bloco')])
        self.assertTrue(all(label.startswith('Meu bloco · f2de30c6 → ')
                            for label in (render_message(p,'en') for p in renamed)))
        # A block with no input says so in the reader's language.
        self.assertEqual(render_message(['Entradas: ','Nenhuma / coleta própria'],'en'),
                         'Inputs: None / retrieval stage')

    def test_file_descriptions_and_source_labels_follow_a_language_change(self):
        """Two lists name a block beside what the reader named.

        Under each file the table says where the result came from, and the
        picker names the source block beside its id. Both were protected whole,
        because a file name and an id must not be translated, and the words of
        ours next to them stayed in the language the list was built in.
        """
        from biomolexplorer.i18n import Data,Name
        from biomolexplorer.ui.artifact_picker import ArtifactPicker
        from biomolexplorer.ui.localization import render_message
        # The line a result file shows, as result_files.py composes it.
        description=['Origem: ',Name('Importar meus arquivos'),Data(' \u00b7 AChE_set_A.csv')]
        self.assertEqual(render_message(description,'pt'),
                         'Origem: Importar meus arquivos \u00b7 AChE_set_A.csv')
        self.assertEqual(render_message(description,'en'),
                         'Source: Import my files \u00b7 AChE_set_A.csv')
        # A caller that gives only the joined text keeps it as it arrived.
        self.assertEqual(render_message([Data('Origem: ACHE \u00b7 compounds')],'en'),
                         'Origem: ACHE \u00b7 compounds')
        page=LocalizedPage(Page(),'pt')
        picker=ArtifactPicker([],{'stage:f2de30c6aaaa':'Importar meus arquivos'},page=page)
        option=picker.source.options[0]
        self.assertEqual(option.text,'Importar meus arquivos \u00b7 f2de30c6')
        page.add(ft.Column([picker.control]))
        page.set_language('en');page.update()
        self.assertEqual(option.text,'Import my files \u00b7 f2de30c6')
        self.assertEqual(option.key,'stage:f2de30c6aaaa')


    def test_engine_failures_follow_a_language_change_and_keep_tool_output(self):
        """A failure is ours around the tool's words, and only ours is written again.

        The result views protected the whole failure, because the lines an
        engine prints must not be translated. That also froze the sentence of
        ours wrapping them, so an English reader met a Portuguese failure.
        """
        from biomolexplorer.ui.feedback import error_message
        from biomolexplorer.ui.localization import render_message
        failure=('Falha na ferramenta chimera (c\u00f3digo 0): '
                 'No MMTK name for atom "HD2" in standard residue "ASN"')
        # Ours is translated; what the tool printed is carried across as it is.
        written=render_message([failure],'en')
        self.assertTrue(written.startswith('Tool chimera failed (exit code 0): '),written)
        self.assertIn('No MMTK name for atom "HD2" in standard residue "ASN"',written)
        self.assertEqual(render_message([failure],'pt'),failure)
        # A failure that is only the engine's output matches nothing and stays.
        self.assertEqual(render_message(['Segmentation fault (core dumped)'],'en'),
                         'Segmentation fault (core dumped)')
        # Carried on the control, it is rewritten when the reader changes language.
        page=LocalizedPage(Page(),'pt')
        text=error_message(ft.Text(),failure,'pt')
        self.assertEqual(text.value,failure)
        page.add(ft.Column([text]))
        page.set_language('en');page.update()
        self.assertTrue(text.value.startswith('Tool chimera failed (exit code 0): '),text.value)

    def test_pose_rejection_reasons_are_written_one_by_one(self):
        """Joined into one line the reasons match nothing; from their keys they do."""
        from biomolexplorer.pose_geometry import REASONS, describe
        from biomolexplorer.ui.localization import Translator, render_message
        keys=['fragments','steric_clash']
        # The joined sentence is what the table used to show, and it does not translate.
        joined=describe(keys)
        self.assertEqual(Translator('en')(joined),joined)
        # Written from the keys, each reason is the reader's.
        parts=[part for key in keys for part in ('; ',REASONS[key])][1:]
        self.assertEqual(render_message(parts,'en'),
                         'The pose contains disconnected fragments.; '
                         'Steric clash with the receptor or cofactors.')
        self.assertEqual(render_message(parts,'pt'),joined)


    def test_the_audit_reads_the_whole_interface_and_unaccented_portuguese(self):
        """What the audit cannot see it cannot report, and exit 0 means nothing.

        Two blind spots let whole screens reach the reader in Portuguese while
        the audit reported success: it recognised Portuguese only by its
        accents, so a label such as 'Arquivo de ligantes' was never examined,
        and it read only the application package, so the sentences the engines
        and the wrappers raise — shown word for word in the result views —
        were never examined either. This fixes both in place.
        """
        import importlib.util
        from pathlib import Path
        root=Path(__file__).parents[1]
        specification=importlib.util.spec_from_file_location(
            'audit_localization',root/'scripts'/'audit_localization.py')
        audit=importlib.util.module_from_spec(specification)
        specification.loader.exec_module(audit)
        for package in ('caad','crawlers','kernel','wrappers'):
            self.assertIn(package,audit.PACKAGES)
        for sentence in ('Arquivo de ligantes','Origem','similaridade pronta',
                         'Receptor preparado reutilizado; sem nova preparacao.',
                         '{0} arquivo(s) selecionado(s)','Selecionar compostos'):
            self.assertTrue(audit.PORTUGUESE.search(sentence),sentence)
        for sentence in ('Prepared receptor reused; no new preparation.',
                         'Ligand file','Source','Total poses','Pose data',
                         'Tanimoto similarity','{0} file(s) selected'):
            self.assertFalse(audit.PORTUGUESE.search(sentence),sentence)
        packages={path.split('/')[1] for path,_,_ in audit.source_messages(root)}
        self.assertTrue(packages-{'biomolexplorer'},
                        'the audit is reading the application package alone')


if __name__=='__main__':unittest.main()
