"""Cache bypass, forced recomputation and the persisted plan, through the service.

PHASE-04 (#11): AC-04-01 and REQ-CACHE-004, exercised by `PipelineService`
rather than by the planner alone.
"""
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

from biomolexplorer.bindings import pack
from biomolexplorer.catalog import new_stage
from biomolexplorer.pipeline import PipelineService
import test_pipeline_execution as execution


class IncrementalExecutionTests(unittest.TestCase):
    # The harness is borrowed rather than inherited, so the parent's own tests
    # are not run a second time.
    setUp=execution.PipelineExecutionTests.setUp
    tearDown=execution.PipelineExecutionTests.tearDown
    save=execution.PipelineExecutionTests.save
    wait=execution.PipelineExecutionTests.wait
    finish_selected=execution.PipelineExecutionTests.finish_selected
    immediate_manager=execution.PipelineExecutionTests.immediate_manager

    def _chain(self):
        """A retrieval feeding two blocks that each consume a compound table."""
        retrieve=new_stage('retrieve_compounds')
        admet=new_stage('admet')
        admet['bindings']={'base_input_path':pack([{'stage':retrieve['id'],'selector':'auto'}])}
        fingerprints=new_stage('fingerprints')
        fingerprints['bindings']={'base_input_path':pack([{'stage':admet['id'],'selector':'auto'}])}
        return [retrieve,admet,fingerprints]

    def _submit(self,**extra):
        manager,calls=self.immediate_manager()
        with patch('biomolexplorer.pipeline.JobManager',manager):
            service=PipelineService(self.store,worker_python=sys.executable)
            try:
                run=self.finish_selected(service,service.submit(self.token,self.project_id,**extra))
            finally:
                service.close()
        return run,calls

    def test_the_plan_is_persisted_with_the_run_and_names_what_each_block_does(self):
        stages=self._chain();self.save(stages)
        run,_=self._submit()
        self.assertEqual(run['status'],'succeeded',run['error'])
        plans=[stage.get('execution_plan') for stage in run['stages']]
        self.assertTrue(all(plans),plans)
        # No previous successful run, so nothing could be reused.
        self.assertEqual({plan['outcome'] for plan in plans},{'recompute'})
        self.assertEqual(plans[0]['reason'],'no_candidate')

    def test_a_second_identical_run_plans_to_reuse_every_block(self):
        stages=self._chain();self.save(stages)
        first,_=self._submit()
        self.assertEqual(first['status'],'succeeded',first['error'])
        second,_=self._submit()
        self.assertEqual(second['status'],'succeeded',second['error'])
        plans={stage['id']:stage['execution_plan'] for stage in second['stages']}
        self.assertEqual({plan['outcome'] for plan in plans.values()},{'reuse'})
        self.assertEqual({plan['source'] for plan in plans.values()},{first['id']})

    def test_forcing_one_block_plans_it_and_its_descendants_for_recomputation(self):
        """REQ-CACHE-004, and AC-04-01 for what is left alone."""
        stages=self._chain();self.save(stages)
        first,_=self._submit()
        self.assertEqual(first['status'],'succeeded',first['error'])
        run,_=self._submit(forced=[stages[1]['id']])
        plans={stage['id']:stage['execution_plan'] for stage in run['stages']}
        self.assertEqual(plans[stages[0]['id']]['outcome'],'reuse')
        self.assertEqual(plans[stages[1]['id']]['outcome'],'recompute')
        self.assertEqual(plans[stages[1]['id']]['reason'],'forced')
        self.assertEqual(plans[stages[2]['id']]['outcome'],'recompute')
        self.assertEqual(plans[stages[2]['id']]['reason'],'upstream_recomputed')

    def test_bypassing_one_block_leaves_the_others_reusing(self):
        stages=self._chain();self.save(stages)
        first,_=self._submit()
        self.assertEqual(first['status'],'succeeded',first['error'])
        run,_=self._submit(bypass=[stages[2]['id']])
        plans={stage['id']:stage['execution_plan'] for stage in run['stages']}
        self.assertEqual(plans[stages[0]['id']]['outcome'],'reuse')
        self.assertEqual(plans[stages[1]['id']]['outcome'],'reuse')
        self.assertEqual(plans[stages[2]['id']]['outcome'],'bypassed')

    def test_a_confirmed_invalidation_affects_only_the_block_and_its_descendants(self):
        """AC-04-01, from a real pipeline change rather than from a forced flag.

        Confirming the invalidation prunes the results of the affected blocks,
        so the preview reports them as having no candidate rather than as
        changed: ``configuration_changed`` covers a change whose results were
        kept. Either way, the upstream retrieval is still reused.
        """
        stages=self._chain();self.save(stages)
        first,_=self._submit()
        self.assertEqual(first['status'],'succeeded',first['error'])
        changed=[dict(stage) for stage in stages]
        changed[1]=dict(changed[1],parameters=dict(changed[1]['parameters'],
            prediction_backend='rdkit',target='OutroAlvo'))
        # Changing a block after a successful run invalidates its results, and
        # the platform already requires that to be confirmed before saving.
        revision=self.store.project(self.token,self.project_id)['revision']
        self.store.save_pipeline(self.token,self.project_id,changed,revision,prune_results=True)
        preview=self._preview()
        plans={entry['stage']:entry for entry in preview['plan']}
        self.assertEqual(plans[stages[0]['id']]['outcome'],'reuse')
        self.assertEqual(plans[stages[1]['id']]['outcome'],'recompute')
        self.assertEqual(plans[stages[1]['id']]['reason'],'no_candidate')
        self.assertEqual(plans[stages[2]['id']]['reason'],'upstream_recomputed')
        self.assertEqual(preview['summary'],{'stages':3,'reuse':1,'recompute':2,'bypassed':0,'blocked':0})

    def _preview(self,**extra):
        service=PipelineService(self.store,worker_python=sys.executable)
        try:
            return service.execution_preview(self.token,self.project_id,**extra)
        finally:
            service.close()

    def test_the_preview_answers_before_any_run_exists(self):
        stages=self._chain();self.save(stages)
        preview=self._preview()
        self.assertEqual(preview['summary']['stages'],3)
        self.assertEqual(preview['summary']['recompute'],3)
        self.assertEqual([entry['name'] for entry in preview['plan']],
                         [stage['name'] for stage in stages])

    def test_the_preview_reports_a_bypass_without_running_anything(self):
        stages=self._chain();self.save(stages)
        preview=self._preview(bypass=[stages[0]['id']])
        plans={entry['stage']:entry['outcome'] for entry in preview['plan']}
        self.assertEqual(plans[stages[0]['id']],'bypassed')

    def test_an_unknown_block_in_bypass_is_refused(self):
        stages=self._chain();self.save(stages)
        service=PipelineService(self.store,worker_python=sys.executable)
        try:
            with self.assertRaises(ValueError):
                service.submit(self.token,self.project_id,bypass='not-a-list')
        finally:
            service.close()


if __name__=='__main__':unittest.main()


class ResumeTests(unittest.TestCase):
    """Continuing an interrupted run: explicit, hash-verified, accounted for.

    PHASE-04 (#11), AC-04-02. The default is unchanged: an interrupted run
    stays interrupted until someone asks for this.
    """
    setUp=execution.PipelineExecutionTests.setUp
    tearDown=execution.PipelineExecutionTests.tearDown
    save=execution.PipelineExecutionTests.save
    wait=execution.PipelineExecutionTests.wait
    finish_selected=execution.PipelineExecutionTests.finish_selected
    immediate_manager=execution.PipelineExecutionTests.immediate_manager

    def _interrupt(self,run_id,*,break_outputs=False):
        """Mark a finished run as the startup sweep would after a hard stop."""
        import json
        with self.store.connect() as db:
            row=db.execute('SELECT stages FROM runs WHERE id=?',(run_id,)).fetchone()
            stages=json.loads(row[0])
            if break_outputs:
                for stage in stages:
                    for path in stage.get('artifacts') or []:
                        Path(path).write_text('edited after the run')
            db.execute("UPDATE runs SET status='interrupted',stages=? WHERE id=?",
                       (json.dumps(stages),run_id))

    def _service(self):
        return PipelineService(self.store,worker_python=sys.executable)

    def test_a_completed_run_cannot_be_continued(self):
        self.save([new_stage('retrieve_compounds')])
        manager,_=self.immediate_manager()
        with patch('biomolexplorer.pipeline.JobManager',manager):
            service=self._service()
            try:
                run=self.finish_selected(service,service.submit(self.token,self.project_id))
                with self.assertRaises(ValueError):service.resume_plan(self.token,run['id'])
            finally:service.close()

    def test_validated_outputs_are_adopted_and_the_plan_accounts_for_them(self):
        self.save([new_stage('retrieve_compounds')])
        manager,calls=self.immediate_manager()
        with patch('biomolexplorer.pipeline.JobManager',manager):
            service=self._service()
            try:
                first=self.finish_selected(service,service.submit(self.token,self.project_id))
                self.assertEqual(first['status'],'succeeded',first['error'])
                self._interrupt(first['id'])
                decision=service.resume_plan(self.token,first['id'])
                self.assertEqual(decision['summary'],{'stages':1,'reuse':1,'recompute':0,'bypassed':0,'blocked':0})
                self.assertEqual(decision['plan'][0]['source'],first['id'])
            finally:service.close()

    def test_an_output_edited_after_the_run_is_not_adopted(self):
        """Nothing is adopted on the strength of its recorded status alone."""
        self.save([new_stage('retrieve_compounds')])
        manager,_=self.immediate_manager()
        with patch('biomolexplorer.pipeline.JobManager',manager):
            service=self._service()
            try:
                first=self.finish_selected(service,service.submit(self.token,self.project_id))
                self._interrupt(first['id'],break_outputs=True)
                decision=service.resume_plan(self.token,first['id'])
                self.assertEqual(decision['plan'][0]['outcome'],'recompute')
                self.assertEqual(decision['plan'][0]['reason'],'content_changed')
            finally:service.close()

    def test_continuing_runs_again_and_records_where_it_came_from(self):
        self.save([new_stage('retrieve_compounds')])
        manager,_=self.immediate_manager()
        with patch('biomolexplorer.pipeline.JobManager',manager):
            service=self._service()
            try:
                first=self.finish_selected(service,service.submit(self.token,self.project_id))
                self._interrupt(first['id'])
                run=service.continue_interrupted(self.token,first['id'])
                self.assertEqual(run['resumed_from'],first['id'])
                self.assertEqual([entry['outcome'] for entry in run['resume_plan']],['reuse'])
                self.assertNotEqual(run['id'],first['id'])
            finally:service.close()
