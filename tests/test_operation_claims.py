"""Single-flight per operation signature, and recovery of a stale claim.

PHASE-04 (#11): AC-04-03 and REQ-CACHE-005.
"""
import os
import socket
import tempfile
import threading
import unittest
from unittest.mock import patch

from biomolexplorer import operation_claims as claims
from biomolexplorer.workspace import WorkspaceStore

SIGNATURE='a'*64


class ClaimTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.store=WorkspaceStore(self.tmp.name)
        self.token=self.store.register('Owner','claims@example.org','owner-password')
        self.pid=self.store.create_project(self.token,'Claims')['id']

    def test_only_the_first_caller_computes_and_the_second_waits(self):
        with self.store.connect() as db:
            won,first=claims.claim(db,SIGNATURE,project_id=self.pid,operation='redocking')
            self.assertTrue(won)
            lost,row=claims.claim(db,SIGNATURE,project_id=self.pid,owner='other')
            self.assertFalse(lost)
            self.assertEqual(row['holder'],first)
            self.assertEqual(row['operation'],'redocking')

    def test_the_holder_keeps_its_own_claim_without_taking_it_twice(self):
        with self.store.connect() as db:
            won,owner=claims.claim(db,SIGNATURE,project_id=self.pid)
            again,same=claims.claim(db,SIGNATURE,project_id=self.pid,owner=owner)
            self.assertTrue(won and again)
            self.assertEqual(same,owner)
            self.assertEqual(db.execute('SELECT COUNT(*) FROM operation_claims').fetchone()[0],1)

    def test_a_released_signature_can_be_claimed_again(self):
        with self.store.connect() as db:
            _,owner=claims.claim(db,SIGNATURE,project_id=self.pid)
            self.assertFalse(claims.release(db,SIGNATURE,'someone else'))
            self.assertTrue(claims.release(db,SIGNATURE,owner))
            self.assertIsNone(claims.held(db,SIGNATURE))
            won,_=claims.claim(db,SIGNATURE,project_id=self.pid,owner='next')
            self.assertTrue(won)

    def test_a_claim_of_a_dead_process_is_taken_over(self):
        with self.store.connect() as db:
            claims.claim(db,SIGNATURE,project_id=self.pid,owner='killed')
            # The process that held it is gone, which is decided by asking the
            # operating system rather than by elapsed time.
            db.execute('UPDATE operation_claims SET process=? WHERE signature=?',(2**31-1,SIGNATURE))
            won,owner=claims.claim(db,SIGNATURE,project_id=self.pid,owner='survivor')
            self.assertTrue(won)
            self.assertEqual(claims.held(db,SIGNATURE)['holder'],'survivor')

    def test_a_live_holder_is_not_dispossessed_however_long_it_takes(self):
        with self.store.connect() as db:
            claims.claim(db,SIGNATURE,project_id=self.pid,owner='busy',now=0.0)
            # The process is this one, so it is alive; the heartbeat is ancient.
            lost,row=claims.claim(db,SIGNATURE,project_id=self.pid,owner='other',now=0.0)
            self.assertFalse(lost)
            # Only once it also looks stale by time does the claim move, and
            # the process check is what decides when the holder is alive.
            self.assertFalse(claims.abandoned(row,now=claims.STALE_SECONDS*2))

    def test_a_claim_from_another_host_is_judged_by_its_heartbeat(self):
        with self.store.connect() as db:
            claims.claim(db,SIGNATURE,project_id=self.pid,owner='remote',now=0.0)
            db.execute('UPDATE operation_claims SET host=? WHERE signature=?',('other-host',SIGNATURE))
            row=claims.held(db,SIGNATURE)
            self.assertFalse(claims.abandoned(row,now=10.0))
            self.assertTrue(claims.abandoned(row,now=claims.STALE_SECONDS+1))

    def test_a_heartbeat_keeps_a_claim_and_only_from_its_holder(self):
        with self.store.connect() as db:
            _,owner=claims.claim(db,SIGNATURE,project_id=self.pid,now=0.0)
            self.assertFalse(claims.heartbeat(db,SIGNATURE,'other',now=50.0))
            self.assertTrue(claims.heartbeat(db,SIGNATURE,owner,now=50.0))
            self.assertEqual(claims.held(db,SIGNATURE)['heartbeat'],50.0)

    def test_opening_the_workspace_recovers_claims_of_dead_processes(self):
        with self.store.connect() as db:
            claims.claim(db,SIGNATURE,project_id=self.pid,owner='killed')
            db.execute('UPDATE operation_claims SET process=? WHERE signature=?',(2**31-1,SIGNATURE))
            claims.claim(db,'b'*64,project_id=self.pid,owner='mine')
        WorkspaceStore(self.tmp.name)
        with self.store.connect() as db:
            self.assertIsNone(claims.held(db,SIGNATURE))
            # The claim of this live process survives the open.
            self.assertIsNotNone(claims.held(db,'b'*64))

    def test_concurrent_claims_of_one_signature_elect_a_single_winner(self):
        """AC-04-03: the computation is claimed once, not once per caller."""
        winners=[];losers=[];errors=[]
        def attempt(index):
            try:
                with self.store.connect() as db:
                    db.execute('BEGIN IMMEDIATE')
                    won,value=claims.claim(db,SIGNATURE,project_id=self.pid,owner='worker-%d'%index)
                    (winners if won else losers).append(index)
            except Exception as error:errors.append(error)
        threads=[threading.Thread(target=attempt,args=(index,)) for index in range(8)]
        for thread in threads:thread.start()
        for thread in threads:thread.join()
        self.assertEqual(errors,[])
        self.assertEqual(len(winners),1,(winners,losers))
        self.assertEqual(len(losers),7)


if __name__=='__main__':unittest.main()
