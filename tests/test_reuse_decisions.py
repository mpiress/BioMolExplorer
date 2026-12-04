"""The recorded reason for reusing, refusing or recomputing a unit.

PHASE-03 (#10), finding F-11: 13 recomputations of an identical signature cost
0.92 h and recorded no reason. REQ-REUSE-003.
"""
import unittest

from biomolexplorer import reuse_decisions as decisions


def unit(key,*,status='succeeded',manifest=True,seconds=None,outcome=None,reason=None):
    value={'cache_key':key,'status':status,
           'artifact_manifest':{'/tmp/a':'a'*64} if manifest else {}}
    if seconds is not None:value['seconds']=seconds
    if outcome:value['reuse_decision']={'outcome':outcome,'reason':reason,
                                        'detail':decisions.REASONS.get(reason,'')}
    return value


class DecisionTests(unittest.TestCase):
    def test_a_hit_in_the_same_run_is_named_as_such(self):
        decision=decisions.classify('k',[unit('k')],enabled=True,
                                    cached={'reused_from_run':'run-a'},source='run')
        self.assertEqual((decision['outcome'],decision['reason']),('reused','reused_same_run'))
        self.assertEqual(decision['from_run'],'run-a')

    def test_a_hit_from_history_is_distinguished_from_one_in_the_run(self):
        decision=decisions.classify('k',[],enabled=True,cached={'reused_from_run':'older'})
        self.assertEqual(decision['reason'],'reused_history')
        self.assertEqual(decision['from_run'],'older')

    def test_a_run_with_reuse_disabled_says_so(self):
        decision=decisions.classify('k',[unit('k')],enabled=False,cached=None)
        self.assertEqual((decision['outcome'],decision['reason']),('recomputed','reuse_disabled'))

    def test_no_candidate_with_the_signature_is_not_the_same_as_a_refusal(self):
        decision=decisions.classify('k',[unit('other')],enabled=True,cached=None)
        self.assertEqual(decision['reason'],'no_candidate')
        # The historical walk refuses for reasons of its own; the decision says
        # that rather than claiming one it did not establish.
        self.assertEqual(decisions.historical(decision)['reason'],'no_historical_match')

    def test_a_candidate_that_did_not_succeed_is_reported_separately(self):
        decision=decisions.classify('k',[unit('k',status='failed')],enabled=True,cached=None)
        self.assertEqual(decision['reason'],'not_succeeded')

    def test_the_case_f11_counted_is_the_one_now_explained(self):
        """Same signature, completed, and still recomputed."""
        decision=decisions.classify('k',[unit('k',status='succeeded')],enabled=True,cached=None)
        self.assertEqual(decision['reason'],'content_changed')
        self.assertIn('conteúdo publicado',decision['detail'])
        # Only a missing candidate is reinterpreted by the historical pass.
        self.assertEqual(decisions.historical(decision)['reason'],'content_changed')

    def test_every_reason_carries_a_sentence(self):
        for reason,sentence in decisions.REASONS.items():
            self.assertTrue(sentence.endswith('.'),reason)


class MetricTests(unittest.TestCase):
    def test_a_run_without_decisions_reports_nothing_rather_than_zero(self):
        summary=decisions.summary([{'operation':'redocking','batches':[]}])
        self.assertEqual(summary['units'],0)
        self.assertIsNone(summary['chr'])
        self.assertIsNone(summary['acr'])

    def test_the_hit_rate_counts_units_and_the_reasons_are_tallied(self):
        stages=[{'operation':'redocking','batches':[
            unit('a',seconds=10.0,outcome='recomputed',reason='no_candidate'),
            unit('b',outcome='reused',reason='reused_history'),
            unit('c',outcome='reused',reason='reused_history'),
            unit('d',seconds=20.0,outcome='recomputed',reason='content_changed')]}]
        summary=decisions.summary(stages)
        self.assertEqual((summary['units'],summary['reused'],summary['recomputed']),(4,2,2))
        self.assertEqual(summary['chr'],0.5)
        self.assertEqual(summary['reasons'],
            {'no_candidate':1,'reused_history':2,'content_changed':1})

    def test_the_avoided_time_is_estimated_from_the_units_that_did_run(self):
        stages=[{'operation':'redocking','batches':[
            unit('a',seconds=10.0,outcome='recomputed',reason='no_candidate'),
            unit('b',seconds=20.0,outcome='recomputed',reason='no_candidate'),
            unit('c',outcome='reused',reason='reused_history')]}]
        summary=decisions.summary(stages)
        # Median of 10 and 20 is 15: one hit avoided about that much.
        self.assertEqual(summary['avoided_seconds'],15.0)
        self.assertEqual(summary['spent_seconds'],30.0)
        self.assertEqual(summary['acr'],round(15/45,4))
        self.assertEqual(summary['unknown_units'],0)

    def test_an_operation_whose_every_unit_was_reused_reports_unknown(self):
        """The seconds a hit avoided were never spent, so they are not invented."""
        stages=[{'operation':'prepare_structures','batches':[
            unit('a',outcome='reused',reason='reused_history'),
            unit('b',outcome='reused',reason='reused_history')]}]
        summary=decisions.summary(stages)
        self.assertEqual(summary['unknown_units'],2)
        self.assertEqual(summary['avoided_seconds'],0.0)
        self.assertIsNone(summary['acr'])
        self.assertEqual(summary['chr'],1.0)

    def test_the_estimate_never_crosses_operations(self):
        stages=[{'operation':'redocking','batches':[unit('a',seconds=100.0,outcome='recomputed',reason='no_candidate')]},
                {'operation':'docking_vina','batches':[unit('b',outcome='reused',reason='reused_history')]}]
        summary=decisions.summary(stages)
        # A reused Vina unit is not credited with a redocking duration.
        self.assertEqual(summary['avoided_seconds'],0.0)
        self.assertEqual(summary['unknown_units'],1)

    def test_a_stage_without_batches_records_its_own_decision(self):
        stages=[dict(unit('a',seconds=5.0,outcome='recomputed',reason='no_candidate'),
                     operation='admet')]
        self.assertEqual(decisions.summary(stages)['units'],1)


if __name__=='__main__':unittest.main()
