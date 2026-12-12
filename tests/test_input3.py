from pathlib import Path
import tempfile
import unittest
from svlofaudit import integrity,io,edits,reproject

class InputChecks(unittest.TestCase):
    def test_upper_limit(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"large.tsv"
            io.write(path,[dict(allele_ref="T"*250000,allele_alt="-")])
            self.assertEqual(len(next(io.read_rows(path))["allele_ref"]),250000)

    def test_raw_ref(self):
        r=dict(allele_ref="",allele_alt="AGC",ref_start0=20,ref_end0=20,raw_ref_check="MISMATCH")
        status,hit,detail=edits._placement(r,dict(seq="A"*60),"A"*57,dict(background={}),20,23)
        self.assertEqual((status,hit),("MISMATCH",None))
        state=dict(allele_status='EXACT')
        integrity.finalize_state(state,{},r,"A"*57,{})
        self.assertEqual(state["allele_status"],"MISMATCH")

    def test_symbolic_uncalled(self):
        r=dict(allele_ref="",allele_alt="",ref_start0=20,ref_end0=21,alt_form="SYMBOLIC")
        s=edits._placement(r,dict(seq="A"*60),"A"*57,dict(background={}),20,23)
        self.assertEqual(s,("UNVERIFIED",None,"SYMBOLIC_ALLELE_NEEDS_SEQUENCE"))

    def test_no_hit_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'a.gff'
            f.write_text("")
            with self.assertRaises(ValueError):
                reproject._parse(f,"W",40,1000)
            f.write_text("##gff-version 3\n")
            self.assertEqual(reproject._parse(f,"W",40,1000),[])

    def test_inversion_only_same_end(self):
        st=dict(cross_loss=True,cross_feature="INVERTED_CDS_BOUNDARY",allele_status="EXACT",body=(0,100))
        h=dict(truncated=False,identity=1,coverage=.6,strand="+",start0=0,end0=40,
               target_start0=0,target_end0=30,ref_aa=50)
        cfg=dict(protein=dict(cross_max_truncated_coverage=.90,intact_min_identity=.95))
        for x in [0,60]:
            why=integrity.cross_evidence(st,dict(seq="A"*100),dict(exons=[(10,160)],ref_start0=x),"C"*200,[h],cfg)
            self.assertEqual(why is None,x==60)
