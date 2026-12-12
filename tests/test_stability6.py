"""Identity stability, fail-closed collisions and non-blocking isoform evidence."""
import gzip
import hashlib
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from svlofaudit import audit_splice, config, io, isoform_review as review, extract_windows as aw


class StableKeys(unittest.TestCase):
    def test_immutable_key(self):
        row = dict(sv_id='A|B',ref_gene_id='C',query_assembly='Q')
        expect = hashlib.sha256(b'["A|B","C","Q"]').hexdigest()[:24]
        self.assertEqual(io.event_id(row), 'L'+expect)
        self.assertEqual(io.event_id(dict(row,ref_start0=8,event='z'), 'W'), 'W'+expect)
        self.assertNotEqual(io.event_id(row),io.event_id(dict(row,sv_id='A',ref_gene_id='B|C')))
        self.assertRegex(io.event_id(dict(row,ref_gene_id='ß/..')),r'^L[0-9a-f]{24}$')

    def test_permutation_and_subset(self):
        original = [dict(sv_id='S',ref_gene_id=f'g{i:03d}',query_assembly='Q') for i in range(64)]
        expected = [io.event_id(row) for row in original]
        for seed in (6101,6102,6103):
            rows = original[:]
            random.Random(seed).shuffle(rows)
            self.assertEqual([io.event_id(r) for r in io.canonical(rows)],expected)
            self.assertEqual([io.event_id(r) for r in io.canonical(rows) if r in rows[:9]],
                             [io.event_id(r) for r in io.canonical(rows[:9])])

    def test_duplicates_collisions_and_empty(self):
        x=dict(sv_id='s',ref_gene_id='g',query_assembly='q')
        with self.assertRaises(ValueError):io.canonical([x,x])
        with self.assertRaises(ValueError):io.canonical([dict(x,sv_id=' ')])
        with patch.object(io,'event_id',return_value='collision'):
            with self.assertRaises(ValueError):io.canonical([x,dict(x,sv_id='z')])

    def test_competition_never_removed_by_sorting(self):
        hit=dict(score=10,mapq=60,query_contig='c',query_start0=8,query_end0=28,strand='+',
                 anchor_start0=0,anchor_end0=20,chain_score=20,chain_second_score=0,
                 matches=20,alignment_columns=20,cigar='20M',raw_record_id='p:1')
        cfg=dict(windows={},minimap2=dict(max_secondary=20,competitor_score_ratio=.95))
        hits=[hit,dict(hit,strand='-',raw_record_id='p:2')]
        a=aw._evaluate(hits,{},cfg)
        self.assertEqual(a,aw._evaluate(hits[::-1],{},cfg))
        self.assertEqual(a[1],'COMPETING_ANCHORS')
        self.assertEqual(aw._evaluate([hit]*21,{},cfg)[1],'ANCHOR_HIT_LIMIT')


class Isoforms(unittest.TestCase):
    def setUp(self):
        self.cfg = config.read(Path(__file__).resolve().parents[1]/'config/defaults.toml')
        self.k = dict(sv_id="s",ref_gene_id="g",query_assembly="q",orf_id="x")
        self.blocks = [dict(self.k, query_contig="chr",strand="-",query_start0=a,query_end0=b,
                            block_status="RECONSTRUCTED") for a,b in [(300,331),(20,50)]]
        self.call = dict(self.k, label="FALSE_LOF_INTACT", reason_code="ORIGINAL")

    def run_check(self,seq=(),pos=(112,225),ann=None,sense='-',alias=False):
        rna=audit_splice.RNA()
        for i,n in enumerate(seq):
            rna.add(audit_splice.Observation('file','STAR',f'L{i}',str(i if not alias else 1),
                'q','q','.','chr',*pos,sense,True,True,n,0,12,file_key=(1,i)))
        row=self.call.copy()
        obs=review.annotate([row],self.blocks,rna,self.cfg,ann,use_rna=bool(seq))
        flag=row.pop(review.FLAG)
        self.assertEqual(self.call,row)
        return flag,obs

    def test_rna_and_filter(self):
        self.assertEqual(self.run_check([3,3])[0],'ALTERNATIVE_RNA')
        for n in ([120],[2,100]):
            self.assertEqual(self.run_check(n)[0],'NONE_DETECTED')
        for kw in [dict(sense='+'),dict(alias=True),dict(pos=(50,300)),dict(pos=(10,90))]:
            self.assertEqual(self.run_check([10,12],**kw)[0],'NONE_DETECTED')
        self.assertEqual(self.run_check()[0],'NOT_EVALUATED')

    def test_matching_cds_span(self):
        with TemporaryDirectory() as d:
            p=Path(d)/'other.gff.gz'
            def model(parts):
                with gzip.open(p,'wt') as f:
                    for a,b in parts:
                        print('chr','test','CDS',a+1,b,'.','-','0','Parent=t',sep='\t',file=f)
            model([(20,112),(225,331)])
            self.assertEqual(self.run_check(ann=p)[0],'ALTERNATIVE_ANNOTATION')
            self.assertEqual(self.run_check([3,3],ann=p)[0],'ALTERNATIVE_ANNOTATION_AND_RNA')
            model([(21,112),(225,331)])
            self.assertEqual(self.run_check(ann=p)[0],'NO_COMPARABLE_ANNOTATION')
            model([(20,50),(300,331)])
            self.assertEqual(self.run_check(ann=p)[0],'NONE_DETECTED')

    def test_incomplete_model(self):
        self.blocks[0]['block_status']='MISSING'
        self.assertEqual(self.run_check([3,3])[0],'NO_RECONSTRUCTED_MODEL')
