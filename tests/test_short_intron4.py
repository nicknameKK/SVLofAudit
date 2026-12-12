"""Paired intron review, independent RNA evidence, and the ORF decision boundary."""
from pathlib import Path
from tempfile import TemporaryDirectory
import copy
import unittest
from svlofaudit import audit_splice as splice, config, triage

CFG = config.read(Path(__file__).resolve().parents[1]/"config/defaults.toml")


def model(lengths):
    seq = "A"*60
    blocks = [(0,60)]
    for size in lengths:
        seq += "GT"+"C"*(size-4)+"AG"
        blocks.append((len(seq),len(seq)+60))
        seq += "A"*60
    return seq,blocks


def assess(old, new, rna=None, *, strand="+", overlap=True, cfg=CFG):
    ref,old_blocks=model(old)
    target,blocks=model(new)
    x=62 if overlap else 7
    edit=dict(delta_nt=new[0]-old[0],effective_ref_start0=x,
              effective_ref_end0=x+(max(old[0]-new[0],0) if overlap else 2))
    return splice.check(ref,target,old_blocks,blocks,"chr",1000 if strand=="+" else 1000+len(target),
                        strand,"Q",rna or splice.RNA(),cfg,edit=edit)


def label(result, *, stop=False):
    state=dict(putative="intronic_or_utr_benign",lost_exon=False,inversion=False,
               short_intron_gate=result["short_intron_gate"])
    hit=dict(identity=1.0,coverage=1.0,frameshifts=0,stop_codons=0)
    orf=dict(terminal_uncertain=False,unresolved_frameshifts=0,internal_stop_count=int(stop),intact=not stop,
             start_ok=True,stop_ok=True,loss_fraction=0.0,query_protein_coverage=1.0,ref_protein_coverage=1.0)
    return triage.judge(state,hit,orf,result["status"],False,CFG)


class Short(unittest.TestCase):
    def test_edges(self):
        for q,reason in [(6,splice.ULTRA),(49,splice.ULTRA),(50,splice.GRAY),(69,splice.GRAY),(70,None)]:
            with self.subTest(q=q):
                s=assess([1000],[q])
                r=label(s)
                self.assertEqual(r["label"],triage.REVIEW if reason else triage.INTACT)
                if reason: self.assertEqual(r["reason_code"],reason)
                self.assertEqual(s["intron_shortened_by_sv"],1)
                self.assertEqual(s["junctions"][0]["min_query_intron_bp"],q)

    def test_native_60_unaffected(self):
        s=assess([60],[60],overlap=False)
        self.assertEqual(label(s)["label"],triage.INTACT)
        self.assertEqual(s["intron_shortened_by_sv"],0)

    def test_unrelated_indel(self):
        s=assess([71],[68],overlap=False)
        self.assertEqual(s["intron_shortened_by_sv"],0)
        self.assertEqual(s["short_intron_gate"],"NOT_REQUIRED")

    def test_native_49(self):
        self.assertEqual(label(assess([49],[49]))["reason_code"],splice.ULTRA)

    def test_per_junction_not_global_minimum(self):
        s=assess([70,51],[55,51])
        self.assertEqual((s["min_ref_intron_bp"],s["min_query_intron_bp"]),(51,51))
        self.assertEqual([r["intron_shortened_by_sv"] for r in s["junctions"]],[1,0])
        self.assertEqual(label(s)["reason_code"],splice.GRAY)

    def test_star_actual_files_both_strands_and_limits(self):
        for q in (6,49,50,69):
            for strand,d in [("+",1),("-",2)]:
                with self.subTest(q=q,strand=strand), TemporaryDirectory() as name:
                    root=Path(name)
                    m=root/"rna.tsv"
                    header="library_id\tsample_id\tquery_assembly\tpath\tmolecule_set_id\n"
                    def star(lib,reads):
                        (root/lib).write_text(f"chr\t1061\t{1060+q}\t{d}\t{d}\t0\t{reads}\t0\t12\n")
                    star("A",3);star("B",4)
                    def observed():
                        return assess([1100],[q],splice.load_rna(root),strand=strand)
                    m.write_text(header+"A\tQ\tQ\tA\tsetA\nB\tQ\tQ\tB\tsetA\n")
                    self.assertEqual(label(observed())["label"],triage.REVIEW)
                    m.write_text(header+"A\tQ\tQ\tA\tsetA\nB\tQ\tQ\tB\tsetB\n")
                    s=observed()
                    self.assertEqual(s["short_intron_gate"],"RNA_SUPPORTED")
                    self.assertEqual(label(s)["label"],triage.INTACT)
                    self.assertNotEqual(label(s,stop=True)["label"],triage.INTACT)
                    star("B",2)
                    self.assertEqual(label(observed())["label"],triage.REVIEW)

    def test_full_length_requires_two_independent_libraries(self):
        with TemporaryDirectory() as name:
            root=Path(name)
            f=root/"isoseq.tsv"
            first="library_id\tsample_id\tquery_assembly\tcontig\tintron_start0\tintron_end0\tstrand\tmolecule_id\tfull_length\tcopy_specific\n"
            line="\tQ\tQ\tchr\t1060\t1080\t+\t"
            def gate(lib,molecule):
                f.write_text(first+"A"+line+"m1\t1\t1\n"+lib+line+molecule+"\t1\t1\n")
                return label(assess([1100],[20],splice.load_rna(root)))["label"]
            self.assertEqual(gate("A","m2"),triage.REVIEW)
            self.assertEqual(gate("B","m1"),triage.REVIEW)
            self.assertEqual(gate("B","m2"),triage.INTACT)

    def test_no_pooling_distinct_chains(self):
        rna=splice.RNA()
        for left,libs in [(1060,"AB"),(1140,"BC")]:
            for lib in libs:
                rna.add(splice.Observation("s","STAR",lib,lib,"Q","Q",".","chr",left,left+20,"+",True,True,
                                           unique=3,overhang=13,file_key=(lib,)))
        self.assertEqual(label(assess([200,20],[20,20],rna))["reason_code"],splice.ULTRA)

    def test_single_exon(self):
        seq,blocks=model([])
        s=splice.check(seq,seq,blocks,blocks,"chr",0,"+","Q",splice.RNA(),CFG)
        self.assertIsNone(s["min_query_intron_bp"])
        self.assertEqual(s["short_intron_gate"],"NOT_REQUIRED")

    def test_configurable(self):
        cfg=copy.deepcopy(CFG)
        cfg["splice"].update(min_spliceable_intron_bp=35,shortened_intron_grayzone_bp=60)
        self.assertEqual(assess([1000],[60],cfg=cfg)["short_intron_gate"],"NOT_REQUIRED")
        self.assertEqual(assess([1000],[43],cfg=cfg)["short_intron_gate"],splice.GRAY)
