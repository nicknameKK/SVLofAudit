import unittest
from pathlib import Path
from svlofaudit import config, integrity, io, triage
CFG=config.read(Path(__file__).resolve().parents[1]/"config/defaults.toml")

class Symmetric(unittest.TestCase):
    def test_insertion(self):
        m=integrity.paired_coverage("M"+"A"*199, "M"+"A"*247, dict(coverage=1.), CFG)
        self.assertAlmostEqual(m['query_protein_coverage'],200/248)
        for tag in ('inframe_or_compensatory_indel','cryptic_splice_rescue'):
            self.assertEqual(integrity.reject_length(tag,dict(coverage=1.),dict(m,loss_fraction=0),CFG),
                             'LARGE_INFRAME_INSERTION_GRAYZONE')
    def test_percent(self):
        for n,gray in [(10,False),(11,True)]:
            m=integrity.paired_coverage("M"+"A"*99, "M"+"A"*(99+n), dict(coverage=1.), CFG)
            self.assertEqual(bool(integrity.reject_length('inframe_or_compensatory_indel',dict(coverage=1),dict(m,loss_fraction=0),CFG)),gray)
    def test_not_hidden_by_gaps(self):
        st=dict(body=(0,3),breaks=(0,0),allele_status="EXACT",edit=dict(delta_nt=2))
        integrity.finalize_state(st,dict(seq='AAA',gap_left_seq='NN',gap_right_seq=''),dict(ref_start0=0,ref_end0=0,allele_ref='',allele_alt='AT'),'GG',CFG)
        self.assertEqual((st['locus_gap_bp'],st['allele_status']),(2,'MISMATCH'))
    def test_negative_empty(self):
        l=dict(ref_strand='-',allele_ref='-',allele_alt='ATG',exons=[(1,3)])
        io.parse_alleles(l)
        ll,_,ww=io.orient(l,'AACG',dict(gap_left_seq='TG',gap_right_seq='AA'))
        self.assertEqual((ll['allele_ref'],ll['allele_alt'],ww['gap_left_seq']),('','CAT','TT'))
    def test_cross_no_shortcut(self):
        st=dict(cross_loss=True,cross_feature='WHOLE_CDS',allele_status='EXACT',body=(0,1))
        args=(dict(seq='GGGG'),dict(exons=[(0,9)]),'ATGAAATAA')
        self.assertIsNone(integrity.cross_evidence(st,*args,[],CFG))
        self.assertIsNotNone(integrity.cross_evidence(dict(st,allele_status='MISMATCH'),*args,[],CFG))
        self.assertIsNotNone(integrity.cross_evidence(st,dict(seq='ATGAAATAA'),*args[1:],[],CFG))
        self.assertIsNotNone(integrity.cross_evidence(st,*args,[dict(coverage=1,truncated=False)],CFG))
