"""The incremental plan: what each block will do in a run, and why.

PHASE-04 (#11): AC-04-01 and the cache bypass / forced recomputation of
REQ-CACHE-004.
"""
import unittest

from biomolexplorer import execution_plan as planner
from biomolexplorer.bindings import pack


def stage(identifier,operation,*parents):
    value={'id':identifier,'operation':operation,'name':operation,'bindings':{},'depends_on':list(parents)}
    if parents:
        value['bindings']={'base_input_path':pack([{'stage':parent,'selector':'auto'} for parent in parents])}
    return value


def pipeline():
    """A retrieval feeding two independent branches, one of which continues."""
    return [stage('retrieve','retrieve_compounds'),
            stage('admet','admet','retrieve'),
            stage('fingerprints','fingerprints','retrieve'),
            stage('similarity','similarity','fingerprints')]


def always(outcome,reason='no_candidate'):
    return lambda value:{'outcome':outcome,'reason':reason,'detail':'',
                         'from_run':'run-old' if outcome=='reused' else None}


class PlanTests(unittest.TestCase):
    def test_every_stage_appears_once_in_execution_order(self):
        entries=planner.plan(pipeline(),decide=always('reused','reused_history'))
        self.assertEqual([entry['stage'] for entry in entries],
                         ['retrieve','admet','fingerprints','similarity'])
        self.assertEqual(planner.summary(entries),
                         {'stages':4,'reuse':4,'recompute':0,'bypassed':0,'blocked':0})

    def test_a_reuse_carries_the_run_it_comes_from(self):
        entries=planner.plan(pipeline(),decide=always('reused','reused_history'))
        self.assertEqual({entry['source'] for entry in entries},{'run-old'})

    def test_forcing_a_block_forces_everything_that_depends_on_it(self):
        """REQ-CACHE-004: an operation and its descendants."""
        entries=planner.plan(pipeline(),decide=always('reused','reused_history'),forced=['fingerprints'])
        outcomes={entry['stage']:entry['outcome'] for entry in entries}
        self.assertEqual(outcomes,{'retrieve':'reuse','admet':'reuse',
                                   'fingerprints':'recompute','similarity':'recompute'})
        reasons={entry['stage']:entry['reason'] for entry in entries}
        self.assertEqual(reasons['fingerprints'],'forced')
        self.assertEqual(reasons['similarity'],'upstream_recomputed')

    def test_a_localized_change_leaves_upstream_and_siblings_reused(self):
        """AC-04-01."""
        entries=planner.plan(pipeline(),decide=always('reused','reused_history'),forced=['admet'])
        outcomes={entry['stage']:entry['outcome'] for entry in entries}
        self.assertEqual(outcomes['retrieve'],'reuse')
        self.assertEqual(outcomes['fingerprints'],'reuse')
        self.assertEqual(outcomes['similarity'],'reuse')
        self.assertEqual(outcomes['admet'],'recompute')

    def test_bypassing_one_block_does_not_bypass_the_others(self):
        entries=planner.plan(pipeline(),decide=always('reused','reused_history'),bypass=['admet'])
        outcomes={entry['stage']:entry['outcome'] for entry in entries}
        self.assertEqual(outcomes['admet'],'bypassed')
        self.assertEqual(outcomes['retrieve'],'reuse')
        # What depends on a bypassed block cannot promise a reuse either.
        self.assertEqual(outcomes['fingerprints'],'reuse')

    def test_a_recompute_upstream_makes_its_descendants_recompute(self):
        def decide(value):
            reused=value['id']!='retrieve'
            return {'outcome':'reused' if reused else 'recomputed',
                    'reason':'reused_history' if reused else 'content_changed','detail':''}
        entries=planner.plan(pipeline(),decide=decide)
        outcomes={entry['stage']:entry['outcome'] for entry in entries}
        self.assertEqual(set(outcomes.values()),{'recompute'})
        reasons={entry['stage']:entry['reason'] for entry in entries}
        self.assertEqual(reasons['retrieve'],'content_changed')
        self.assertEqual(reasons['admet'],'upstream_recomputed')

    def test_a_missing_dependency_blocks_the_block_and_its_descendants(self):
        stages=[stage('admet','admet','absent'),stage('similarity','similarity','admet')]
        entries=planner.plan(stages,decide=always('reused'),order=['admet','similarity'])
        self.assertEqual([entry['outcome'] for entry in entries],['blocked','blocked'])
        self.assertEqual(entries[0]['reason'],'missing_dependency')
        self.assertEqual(entries[0]['depends_on'],['absent'])
        self.assertEqual(entries[1]['reason'],'blocked_dependency')
        self.assertEqual(planner.summary(entries)['blocked'],2)

    def test_the_plan_is_deterministic_for_the_same_state(self):
        stages=pipeline()
        first=planner.plan(stages,decide=always('reused','reused_history'),forced=['retrieve'])
        second=planner.plan(stages,decide=always('reused','reused_history'),forced=['retrieve'])
        self.assertEqual(first,second)

    def test_an_unknown_stage_in_bypass_or_forced_is_ignored(self):
        entries=planner.plan(pipeline(),decide=always('reused','reused_history'),
                             bypass=['absent'],forced=['absent'])
        self.assertEqual(planner.summary(entries)['reuse'],4)

    def test_the_plan_is_attached_to_the_stages_it_describes(self):
        stages=pipeline()
        entries=planner.plan(stages,decide=always('reused','reused_history'),forced=['fingerprints'])
        planner.attach(stages,entries)
        recorded={value['id']:value['execution_plan']['outcome'] for value in stages}
        self.assertEqual(recorded,{'retrieve':'reuse','admet':'reuse',
                                   'fingerprints':'recompute','similarity':'recompute'})
        self.assertNotIn('stage',stages[0]['execution_plan'])

    def test_every_reason_the_planner_states_itself_carries_a_sentence(self):
        for reason,sentence in planner.REASONS.items():
            self.assertTrue(sentence.endswith('.'),reason)

    def test_the_configuration_digest_sees_science_and_ignores_appearance(self):
        """What the preview compares when results were kept."""
        base=stage('admet','admet');base['parameters']={'target':'Alvo','prediction_backend':'rdkit'}
        same=dict(base,name='Outro nome para o mesmo bloco')
        self.assertEqual(planner.configuration_digest(base),planner.configuration_digest(same))
        changed=dict(base,parameters={'target':'Alvo','prediction_backend':'admet_ai'})
        self.assertNotEqual(planner.configuration_digest(base),planner.configuration_digest(changed))
        disabled=dict(base,enabled=False)
        self.assertNotEqual(planner.configuration_digest(base),planner.configuration_digest(disabled))

    def test_the_configuration_digest_reads_a_recorded_stage_as_well_as_a_pipeline_one(self):
        """A run records the block under ``configuration``; a pipeline does not."""
        current=stage('admet','admet');current['parameters']={'target':'Alvo'}
        recorded={'id':'admet','operation':'admet','configuration':dict(current)}
        self.assertEqual(planner.configuration_digest(current),planner.configuration_digest(recorded))

    def test_descendants_follows_the_graph_not_the_order(self):
        stages=pipeline()
        self.assertEqual(planner.descendants(stages,['retrieve']),
                         {'admet','fingerprints','similarity'})
        self.assertEqual(planner.descendants(stages,['fingerprints']),{'similarity'})
        self.assertEqual(planner.descendants(stages,['similarity']),set())


if __name__=='__main__':unittest.main()
