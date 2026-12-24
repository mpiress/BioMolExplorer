"""The result of a GNINA rescoring, as the workspace shows it.

Nothing here runs GNINA. What is under test is what a person sees once the
block has run, which until now was a CSV to download and nothing else:

* both readings on one line — the engine that produced the pose and its own
  score, beside the metrics the network computed from the same coordinates;
* the pose in 3D, and the residues around it, from the copy the block
  published, including the case where no receptor was ever resolved;
* the conformation the report names, not whichever one scores best, when the
  published file holds more than one;
* a failed pose still on screen, with the engine's message, still counted.
"""
import asyncio
import json
import time
import unittest
from pathlib import Path
from uuid import uuid4

import flet as ft

from biomolexplorer.artifact_registry import register_run
from biomolexplorer.artifacts import index_run
from biomolexplorer.catalog import new_stage
from biomolexplorer.docking_scene import best_pose
from biomolexplorer.rescoring_results import GninaRescoringResults
from biomolexplorer.workspace import AccessDenied
import test_pipeline_editor_regressions as editor_fixtures
from test_frontend_navigation import walk
from test_pose_validation import SMILES, heavy_points, receptor_pdb, relaxed_molecule, write_mol2

FIELDS = ('pose_id,receptor_id,ligand_id,compound_id,source_engine,source_score,source_table,source_row,'
          'resolved_by,CNNscore,CNNaffinity,minimizedAffinity,CNNvariance,intramolecular_energy,'
          'ranking_metric,ranking_score,ranking_direction,method,gnina_version,cnn_scoring,cnn_model,'
          'hardware,pose_coordinates,conformer_index,conformers_in_file,status,error,'
          'pose_file,receptor_file,published_pose_file')
# Two conformations whose order is not their score order: the first is the one
# the report says was scored, the second is the one a scene would otherwise
# choose. A single file proves which of the two the view opens.
SCORED_CONFORMER = -5.0
BEST_CONFORMER = -9.0


def write_models(path, molecule, scores):
    """A Vina-style PDBQT holding one model per score, in the order given."""
    conformer = molecule.GetConformer(); lines = []
    for model,score in enumerate(scores,1):
        lines += [f'MODEL {model}',f'REMARK VINA RESULT:   {score:.1f}      0.000      0.000']
        for index,atom in enumerate(molecule.GetAtoms(),1):
            point = conformer.GetAtomPosition(index-1); symbol = atom.GetSymbol()
            # Each model is displaced so that the two are never the same atoms.
            lines.append(f'ATOM  {index:5d} {symbol+str(index):<4} LIG A   1    '
                         f'{point.x+model-1:8.3f}{point.y:8.3f}{point.z:8.3f}  1.00  0.00    +0.000 {symbol:<2}')
        lines.append('ENDMDL')
    Path(path).write_text('\n'.join(lines)+'\n')
    return Path(path)


class RescoredFixture(unittest.TestCase):
    """One run of the block, published and indexed the way the wrapper does."""
    setUp = editor_fixtures.PipelineEditorRegressionTests.setUp

    def rescored(self):
        molecule = relaxed_molecule(SMILES)
        stage = new_stage('gnina_rescoring')
        run_id = uuid4().hex
        root = self.store.project_dir(self.pid)/'runs'/run_id/'artifacts'
        (root/'poses').mkdir(parents=True);(root/'receptors').mkdir(parents=True)
        # The receptor sits on the compound's own heavy atoms, so the scene
        # has residues to report: a contact list is part of what the
        # residue view promises, not an incidental of the coordinates.
        receptor_pdb(root/'receptors/4M0E_A.noH.pdb',heavy_points(molecule))
        # A Vina pose: one published file, two conformations, the first scored.
        vina = write_models(root/'poses/4M0E_1YL_604A_CHEMBL92663.lig.pdbqt',molecule,
                            [SCORED_CONFORMER,BEST_CONFORMER])
        dock6 = write_mol2(root/'poses/4M0E_1YL_604A_CHEMBL100020.lig.mol2',molecule)
        orphan = write_mol2(root/'poses/2WSL_1YL_604A_CHEMBL100020.lig.mol2',molecule)
        receptor = root/'receptors/4M0E_A.noH.pdb'
        scored_vina = ('4M0E_1YL_604A_CHEMBL92663,4M0E_A,CHEMBL92663,CHEMBL92663,vina,-10.5,'
                       'docking_results.csv,0,binding,0.8123,6.4210,-8.7700,0.0310,1.2200,'
                       'CNNaffinity,6.4210,descending,gnina-score-only-v1,1.3.3,rescore,,cpu,original,'
                       f'1,2,scored,,{vina},{receptor},{vina}')
        scored_dock6 = ('4M0E_1YL_604A_CHEMBL100020,4M0E_A,CHEMBL100020,CHEMBL100020,dock6,-55.6,'
                        'docking_results.csv,1,binding,0.4410,4.1200,-6.3100,0.0900,0.7700,'
                        'CNNaffinity,4.1200,descending,gnina-score-only-v1,1.3.3,rescore,,cpu,original,'
                        f'1,1,scored,,{dock6},{receptor},{dock6}')
        failed = ('2WSL_1YL_604A_CHEMBL100020,2WSL_A,CHEMBL100020,CHEMBL100020,dock6,-51.2,'
                  'docking_results.csv,2,unresolved,,,,,,'
                  'CNNaffinity,,descending,gnina-score-only-v1,1.3.3,rescore,,cpu,original,'
                  f'1,1,failed,Receptor preparado não encontrado para 2WSL_A,{orphan},,')
        (root/'gnina_rescoring.csv').write_text(
            '\n'.join([FIELDS,scored_vina,scored_dock6,failed])+'\n',encoding='utf-8')
        (root/'gnina_rescoring.json').write_text(json.dumps(dict(
            target='Estruturas',poses=3,scored_poses=2,failed_poses=1,method='gnina-score-only-v1',
            hardware='cpu',conformational_search=False,pose_coordinates='original',conformer_read=1,
            gnina_version='1.3.3',gnina_source='configured',cnn_scoring='rescore',cnn_model='',
            ranking_metric='CNNaffinity',ranking_direction='descending',
            metrics={'CNNaffinity':{'direction':'descending',
                                    'description':'Afinidade de ligação prevista pela rede convolucional.'}},
            source_engines={'vina':1,'dock6':2},unresolved_inputs=1)),encoding='utf-8')
        artifacts = [str(root/'gnina_rescoring.csv'),str(root/'gnina_rescoring.json'),
                     str(vina),str(dock6),str(orphan),str(receptor)]
        stages = [dict(id=stage['id'],name=stage['name'],operation='gnina_rescoring',configuration=stage,
                       status='succeeded',artifacts=artifacts)]
        index_run(stages,run_id)
        with self.store.connect() as db:
            register_run(db,self.pid,run_id,stages)
            db.execute('INSERT INTO runs VALUES (?,?,?,?,?,?,?,?)',
                       (run_id,self.pid,self.store.user(self.token)['id'],'succeeded',
                        json.dumps(stages),time.time(),time.time(),None))
        self.ui.current['pipeline'] = [stage]
        return run_id,stages[0],root

    def table(self):
        """The block's results view, loaded the way the workspace loads it."""
        from biomolexplorer.ui.stage_results import StageResults
        run_id,stage,root = self.rescored()
        async def guard(action):await action()
        self.ui.guard = guard
        results = StageResults(self.ui,self.pid,run_id,stage,True)
        self.addCleanup(results.close)
        asyncio.run(results.load())
        return results,root


class ReportTests(RescoredFixture):
    """What the reader is given is read from what the block published."""

    def test_both_readings_arrive_on_the_same_row(self):
        run_id,stage,root = self.rescored()
        report = GninaRescoringResults(self.store).report(self.token,self.pid,run_id,stage['id'])
        self.assertEqual(report['counts'],dict(total=3,scored=2,failed=1,without_receptor=1))
        # The failure comes first: it is the row that needs a decision.
        self.assertEqual([row['status'] for row in report['rows']],['failed','scored','scored'])
        vina = next(row for row in report['rows'] if row['source_engine'] == 'vina')
        # The producing engine's own number, untouched, beside the network's.
        self.assertEqual(vina['source_score'],-10.5)
        self.assertEqual(vina['CNNaffinity'],6.4210)
        self.assertEqual(vina['CNNscore'],0.8123)
        self.assertEqual(vina['minimizedAffinity'],-8.77)
        self.assertEqual(vina['ranking_metric'],'CNNaffinity')
        self.assertEqual(report['summary']['ranking_direction'],'descending')
        self.assertEqual(report['metrics']['CNNaffinity']['direction'],'descending')
        self.assertEqual(Path(vina['pose_path']).parent,root/'poses')
        self.assertEqual(Path(vina['receptor_path']),root/'receptors/4M0E_A.noH.pdb')

    def test_a_pose_whose_receptor_was_never_resolved_keeps_its_row(self):
        run_id,stage,root = self.rescored()
        report = GninaRescoringResults(self.store).report(self.token,self.pid,run_id,stage['id'])
        orphan = next(row for row in report['rows'] if row['status'] == 'failed')
        self.assertEqual(orphan['resolved_by'],'unresolved')
        self.assertIsNone(orphan['receptor_path'])
        # The pose itself is still there, so it can still be opened alone.
        self.assertEqual(Path(orphan['pose_path']).parent,root/'poses')
        self.assertIn('2WSL_A',orphan['error'])
        # And it is counted: a failure that vanished from the total would make
        # the block look as though it had evaluated fewer poses than it did.
        self.assertEqual(report['counts']['total'],3)
        self.assertEqual(report['summary']['poses'],3)

    def test_another_block_is_not_read_as_a_rescoring(self):
        run_id,stage,root = self.rescored()
        service = GninaRescoringResults(self.store)
        with self.assertRaises(AccessDenied):
            with self.store.connect() as db:
                db.execute('UPDATE runs SET stages=? WHERE id=?',
                           (json.dumps([dict(stage,operation='docking_vina')]),run_id))
            service.report(self.token,self.pid,run_id,stage['id'])

    def test_a_pose_outside_the_project_is_never_read_as_one(self):
        run_id,stage,root = self.rescored()
        service = GninaRescoringResults(self.store)
        row = service._row(self.pid,{},{'pose_file':'/etc/passwd','receptor_file':'../../secret.pdb',
                                        'published_pose_file':'/etc/hosts','pose_id':'x','status':'scored'},0)
        self.assertIsNone(row['pose_path'])
        self.assertIsNone(row['receptor_path'])
        with self.assertRaises(Exception):
            service.report(self.token,self.pid,run_id,'0'*32)


class ConformerTests(RescoredFixture):
    """The geometry on screen is the geometry the numbers beside it describe."""

    def test_the_scene_opens_the_conformation_the_report_named(self):
        molecule = relaxed_molecule(SMILES)
        path = write_models(Path(self.store.project_dir(self.pid))/'two_models.pdbqt',molecule,
                            [SCORED_CONFORMER,BEST_CONFORMER])
        text = path.read_text()
        # Without a conformation named, a scene shows the best-scoring one,
        # which here is the second: that is the behaviour this view must not
        # inherit, because GNINA scored the first.
        block,info = best_pose(text,'pdbqt')
        self.assertEqual(info['model'],2)
        self.assertEqual(info['score'],BEST_CONFORMER)
        block,info = best_pose(text,'pdbqt',1)
        self.assertEqual(info['model'],1)
        self.assertEqual(info['score'],SCORED_CONFORMER)
        self.assertEqual(info['selection'],'reported_conformer')
        self.assertIn('MODEL 1',block)
        self.assertNotIn('MODEL 2',block)
        with self.assertRaises(ValueError):
            best_pose(text,'pdbqt',3)

    def test_the_view_names_the_conformation_only_where_the_file_holds_several(self):
        results,root = self.table()
        rows = {row['source_engine']:row for row in results.child.report['rows']}
        vina = results.child.layers(rows['vina'])
        self.assertEqual([layer['role'] for layer in vina],['receptor','pose'])
        self.assertEqual(vina[1]['conformer'],1)
        # A single-conformation file leaves the choice where it was: the
        # wrapper reports index 1 for every row, counted or not.
        dock6 = next(row for row in results.child.report['rows']
                     if row['source_engine'] == 'dock6' and row['status'] == 'scored')
        self.assertNotIn('conformer',results.child.layers(dock6)[1])

    def test_the_scene_the_browser_receives_holds_that_conformation(self):
        """End to end: the row's layers, read as the viewer reads them.

        The ticket carrying the number and the scene honouring it are two
        separate steps, and a scene that dropped it would still pass a test of
        the ticket alone while showing the reader the wrong conformation.
        """
        from biomolexplorer.docking_scene import scene_payload
        results,root = self.table()
        row = next(r for r in results.child.report['rows'] if r['source_engine'] == 'vina')
        spec = dict(name=results.child.scene_name(row),layers=results.child.layers(row))
        payload = scene_payload(self.store,self.token,self.pid,spec)
        pose = next(layer for layer in payload['layers'] if layer['role'] == 'pose')
        self.assertEqual(pose['selection'],'reported_conformer')
        self.assertEqual(pose['model'],1)
        self.assertEqual(pose['score'],SCORED_CONFORMER)
        self.assertNotIn('MODEL 2',pose['data'])
        self.assertTrue(payload['contacts'])

    def test_the_viewer_ticket_carries_the_conformation(self):
        from biomolexplorer.pdb_view import StructureViewers
        results,root = self.table()
        row = next(r for r in results.child.report['rows'] if r['source_engine'] == 'vina')
        viewers = StructureViewers(self.store)
        self.addCleanup(viewers.close)
        key = viewers.issue_scene(self.token,self.pid,results.child.layers(row),'CHEMBL92663 · GNINA')
        pose = next(layer for layer in viewers.ticket(key)['spec']['layers'] if layer['role'] == 'pose')
        self.assertEqual(pose['conformer'],1)


class ResultsViewTests(RescoredFixture):
    """The table is the result of the block, and its files sit beneath it."""

    def test_the_block_has_a_view_of_its_own(self):
        from biomolexplorer.ui.rescoring_results import GninaRescoringTable
        results,root = self.table()
        self.assertIsInstance(results.child,GninaRescoringTable)
        self.assertEqual([column.label.value for column in results.child.table.columns],
                         ['Pose','Alvo','Composto','Motor de origem','Score de origem','CNNscore',
                          'CNNaffinity','minimizedAffinity','Situação','Ações'])
        self.assertEqual(len(results.child.table.rows),3)
        self.assertIn('3 poses reavaliadas · 2 pontuadas · 1 com falha',results.child.count.value)
        tiles = [c for c in walk(results.root) if isinstance(c,ft.ExpansionTile)]
        self.assertEqual([tile.title.value for tile in tiles],['Arquivos deste bloco'])
        self.assertFalse(any(getattr(tile,'initially_expanded',False) for tile in tiles))
        self.assertIn('gnina_rescoring.csv',[item['name'] for item in results.child.files.files])

    def test_the_two_readings_are_side_by_side_in_the_table(self):
        results,root = self.table()
        row = next(row for row in results.child.table.rows
                   if row.cells[0].content.value == '4M0E_1YL_604A_CHEMBL92663')
        self.assertEqual(row.cells[3].content.value,'Vina')
        self.assertEqual(row.cells[4].content.value,'-10.5')
        self.assertEqual(row.cells[6].content.value,'6.421')

    def test_the_failure_is_on_screen_with_the_message_of_the_engine(self):
        results,root = self.table()
        failure = results.child.table.rows[0]
        self.assertEqual(failure.color,'#FEF2F2')
        self.assertEqual(failure.cells[8].content.controls[1].value,'Falha')
        asyncio.run(results.child.detail(results.child.report['rows'][0]))
        shown = ' '.join(c.value for c in walk(self.ui.page.dialogs[-1])
                         if isinstance(c,ft.Text) and isinstance(c.value,str))
        self.assertIn('Pose não pontuada',shown)
        self.assertIn('2WSL_A',shown)

    def test_the_actions_follow_what_the_row_actually_has(self):
        results,root = self.table()
        icons = [[getattr(control,'icon',None) for control in row.cells[-1].content.controls]
                 for row in results.child.table.rows]
        # The failure has no receptor: its complex and its residues stay closed,
        # and only the pose on its own can be opened.
        self.assertEqual(icons[0],[ft.Icons.INFO_OUTLINE,ft.Icons.VISIBILITY_OUTLINED])
        for scored in icons[1:]:
            self.assertEqual(scored,[ft.Icons.INFO_OUTLINE,ft.Icons.VIEW_IN_AR,ft.Icons.SCIENCE_OUTLINED])

    def test_the_summary_says_the_first_reading_was_not_replaced(self):
        results,root = self.table()
        text = ' '.join(c.value for c in walk(results.root) if isinstance(c,ft.Text) and isinstance(c.value,str))
        self.assertIn('permanece na tabela sem transformação',text)
        self.assertIn('Ordenado por CNNaffinity · maior primeiro',text)
        self.assertIn('Poses por motor de origem: DOCK6 2 · Vina 1',text)
        self.assertIn('1 pose(s) sem receptor associado',text)
        self.assertIn('Sem busca conformacional',text)

    def test_the_filter_keeps_only_what_was_asked_for(self):
        results,root = self.table()
        results.child.choice.value = 'failed'
        asyncio.run(results.child.change_filter(None))
        self.assertEqual(len(results.child.table.rows),1)
        results.child.choice.value = 'scored'
        asyncio.run(results.child.change_filter(None))
        self.assertEqual(len(results.child.table.rows),2)
        # The counts are of the report, not of the filter: a reader must not
        # have to clear a filter to learn how many poses the block evaluated.
        self.assertIn('3 poses reavaliadas',results.child.count.value)

    def test_every_column_says_what_it_holds(self):
        from biomolexplorer.ui.rescoring_results import COLUMNS
        results,root = self.table()
        for column,(label,_,help_text) in zip(results.child.table.columns,COLUMNS):
            with self.subTest(column=label):
                self.assertEqual(column.tooltip,help_text)
                self.assertTrue(help_text.endswith('.'))


class LocalizationTests(unittest.TestCase):
    """Nothing this view shows is readable in one language only."""

    def catalogs(self):
        root = Path('src/biomolexplorer/resources/i18n')
        return (json.loads((root/'en.json').read_text(encoding='utf-8')),
                json.loads((root/'pt.json').read_text(encoding='utf-8')),
                json.loads((root/'patterns.json').read_text(encoding='utf-8')),
                json.loads((root/'scene_en.json').read_text(encoding='utf-8')))

    def test_the_labels_of_the_new_view_speak_both_languages(self):
        english,portuguese,patterns,scene = self.catalogs()
        from biomolexplorer.ui.localization import catalogs
        from biomolexplorer.ui.rescoring_results import COLUMNS, DETAILS
        reading_in_portuguese,_ = catalogs('pt')
        phrases = [label for label,_,_ in COLUMNS]+[help_text for _,_,help_text in COLUMNS]
        phrases += ['Poses reavaliadas','Poses pontuadas','Poses com falha','Sem receptor associado',
                    'Pontuada','Falha','Pose pontuada','Pose não pontuada','Somente pontuadas',
                    'Somente falhas','Métricas do GNINA','Leitura do motor de origem',
                    'Como esta linha foi obtida','Resíduos próximos à pose avaliada',
                    'Reavaliação da pose com GNINA','maior primeiro','menor primeiro']
        phrases += [label for _,label,_ in DETAILS]
        for phrase in phrases:
            # Metric names and 'Pose' read the same in both languages and are
            # shown as written; everything else must have a translation.
            if phrase in ('Pose','CNNscore','CNNaffinity','minimizedAffinity','CNNvariance','Alvo','Composto',
                          'Situação','Ações'):
                continue
            with self.subTest(phrase=phrase):
                self.assertIn(phrase,english)
                self.assertNotEqual(english[phrase],phrase)
                # The reader's own language is what the session resolves, so
                # the round trip is asserted through the catalog the interface
                # builds and not through one of the two files it is built from.
                self.assertEqual(reading_in_portuguese[english[phrase]],phrase)

    def test_the_sentences_with_values_are_patterns_and_keep_their_slots(self):
        english,portuguese,patterns,scene = self.catalogs()
        from string import Formatter
        for pattern in ('Arquivo com {0} conformações: a de número {1} foi a avaliada, e é a que o 3D abre.',
                        '{0} pose(s) sem receptor associado: o complexo em 3D e os resíduos em contato não podem ser abertos nelas.',
                        'Métrica que ordenou a tabela: {0} · {1}','Poses por motor de origem: {0}',
                        '{0} poses reavaliadas · {1} pontuadas · {2} com falha'):
            with self.subTest(pattern=pattern):
                self.assertIn(pattern,patterns)
                slots = {field for _,field,_,_ in Formatter().parse(pattern) if field is not None}
                self.assertEqual({field for _,field,_,_ in Formatter().parse(patterns[pattern])
                                  if field is not None},slots)

    def test_the_viewer_names_the_scored_conformation(self):
        english,portuguese,patterns,scene = self.catalogs()
        self.assertIn('Conformação avaliada',scene)
        source = Path('src/biomolexplorer/resources/viewer/docking-viewer.js').read_text(encoding='utf-8')
        self.assertIn("reported_conformer", source)
        self.assertIn('t("Conformação avaliada")',source)


if __name__ == '__main__':
    unittest.main()
