import unittest
from pathlib import Path
from svlofaudit import orf,config,intron_gain,audit_splice as sj

class IntronGainTest(unittest.TestCase):
    def setUp(self):
        self.cfg=config.read(Path(__file__).resolve().parents[1]/'config/defaults.toml')

    def attempt(self, *, strand='+',reads=(3,3),overhang=12,kind='STAR',alias=False,
                coverage=1.,status='INTACT',motif='GT',length=60,gap=False,assembly='C',
                mismatch=0,duplicate=False,hit_start=33, verified=True):
        ref='ATG'+'GCT'*35+'TAA'
        add=motif+'TTAA'+'G'*(length-8)+'AG'
        pos=hit_start
        seq=ref[:pos]+add+ref[pos:]
        win=dict(query_contig='ch',query_start0=88,query_end0=88+len(seq),seq=seq,strand=strand)
        rn=sj.RNA()
        x,y=orf.global_interval(win,pos,pos+length)
        for i,n in enumerate(reads):
            rn.add(sj.Observation('file',kind,'lib'+str(i),str(0 if alias else i),assembly,
                assembly,'.','ch',x,y+mismatch,strand,True,True,n,0,overhang,'read'+str(i),True,
                (3,0 if duplicate else i)))
        locus=dict(svtype='INS',query_assembly='C',exons=[(0,len(ref))])
        state=dict(coding=True,resolved=True,locus_gap_bp=gap,allele_status='EXACT' if verified else 'MISMATCH',
                   breaks=(pos,pos+length),edit=dict(effective_ref_start0=pos,effective_ref_end0=pos,edit_type='INS',
                        delta_nt=length,ref_seq='.',alt_seq=add))
        blocks=[(0,len(seq))]
        sp=dict(status=status,exons=blocks,support=[],junctions=[],short_intron_gate='NOT_REQUIRED')
        raw=orf.inspect(seq,blocks,len(ref))[0]
        t,res=intron_gain.check(locus,win,state,sp,raw,{'coverage':coverage},ref,rn,self.cfg)
        return t,res

    def test_both_strands_and_exact_threshold(self):
        for strand in '+-':
            t,r=self.attempt(strand=strand,coverage=.9)
            self.assertTrue(r[0]['intact'])
            self.assertEqual(t[0]['selected'],1)
            self.assertEqual(t[0]['post_query_cov'],1)
            self.assertGreater(t[0]['pre_stops'],0)
            self.assertEqual(t[0]['post_stops'],0)

    def test_only_sequence_or_one_library(self):
        for amounts in [(),(200,),(2,300)]:
            self.assertIsNone(self.attempt(reads=amounts)[1])
        self.assertIsNone(self.attempt(overhang=11)[1])

    def test_library_alias_and_file(self):
        self.assertIsNone(self.attempt(alias=True)[1])
        self.assertIsNone(self.attempt(duplicate=True)[1])

    def test_independent_isoseq(self):
        self.assertIsNotNone(self.attempt(kind='Iso-Seq')[1])
        self.assertIsNone(self.attempt(kind='Iso-Seq',alias=True)[1])

    def test_assembly_and_strand_and_coordinate(self):
        self.assertIsNone(self.attempt(assembly='other')[1])
        self.assertIsNone(self.attempt(mismatch=1)[1])
        self.assertIsNone(self.attempt(status='DISRUPTED')[1])

    def test_length_and_motif(self):
        self.assertIsNone(self.attempt(length=48)[1])
        self.assertIsNone(self.attempt(motif='CC')[1])

    def test_physical_and_coverage_gates(self):
        for opt in [dict(gap=True),dict(verified=False),dict(coverage=.899),dict(hit_start=0)]:
            self.assertIsNone(self.attempt(**opt)[1])

    def test_switch(self):
        self.cfg['splice']['de_novo_intron_splicing']=False
        self.assertIsNone(self.attempt()[1])
