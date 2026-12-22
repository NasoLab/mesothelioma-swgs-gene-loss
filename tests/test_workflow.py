import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

from examples.make_evidence import generate
from swgs import bam, context, hf, pre, prepare, qc, structure, sw20
from swgs.call_six_gene import call
from swgs.interval_annotation import Evidence, bases, intersect, union


class EvidenceTest(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        path = Path(folder.name) / "example"
        generate(path)
        self.x = pd.read_csv(path/"measurements.csv", float_precision="round_trip")
        self.bank = pd.read_csv(path/"normal_bank.csv")

    def test_six_paths(self):
        result = call(self.x, self.bank)
        self.assertEqual(list(result.prediction.fillna("NA")),
                         ["LOSS", "NO_LOSS", "LOSS", "NO_LOSS", "LOSS", "NA"])
        self.assertEqual(list(result.route), ["SW20_primary", "SW20_primary", "attenuation_rescue",
                                              "SW20_primary", "PRE_fallback", "PRE_fallback"])
        self.assertEqual(list(result.rescue_unassessed), [False, False, False, True, False, False])
        self.assertFalse(result.decision_available.iloc[-1])

    def test_spatial_gate_and_single_bin(self):
        self.x["PRE_flank"] = self.x["PRE_arm"] = 1.
        self.x["native_gene_bin_n"] = 1
        self.x["native_gene_bin_PRE_median"] = .1
        self.assertEqual(call(self.x, self.bank).prediction.iloc[2], "NO_LOSS")
        self.x["native_gene_bin_n"] = 2
        self.assertEqual(call(self.x, self.bank).prediction.iloc[2], "LOSS")
        self.x["native_gene_bin_n"] = 1
        self.x["PRE_arm"] = .85
        self.assertTrue(call(self.x, self.bank).spatial_corroboration.all())
        self.x["PRE_arm"] = np.nextafter(.85, 1.)
        self.assertFalse(call(self.x, self.bank).spatial_corroboration.any())

    def test_rescue_uses_relative_pre(self):
        self.bank["PRE_exact_ratio"] = .8
        self.assertEqual(call(self.x, self.bank).prediction.iloc[2], "NO_LOSS")

    def test_zero_fallback_and_incomplete(self):
        self.x["raw_mean_coverage"] = self.x["PRE_exact_ratio"] = 0.
        result = call(self.x, self.bank)
        self.assertEqual(result.prediction.iloc[4], "LOSS")
        self.assertTrue(np.isneginf(result.p_log2.iloc[4]))
        self.x["flank_left_n"] = 0
        self.assertFalse(call(self.x, self.bank).decision_available.iloc[4])

    def test_malformed_donor_and_bank(self):
        self.x["donor_count"] = .5
        with self.assertRaises(ValueError):
            call(self.x, self.bank)
        self.x["donor_count"] = 2
        self.bank["PRE_arm"] = 0
        with self.assertRaises(ValueError):
            call(self.x, self.bank)

    def test_paired_thresholds(self):
        for value, band in [(.70, "strong"), (.85, "intermediate"), (np.nextafter(.85, 1.), "baseline")]:
            self.assertEqual(sw20.evidence_band(value), band)


class IntervalTest(unittest.TestCase):
    def test_coordinate_conventions(self):
        self.assertEqual(structure.closed(1, 1), (0, 1))
        self.assertEqual(intersect(((0, 7),), ((7, 20),)), ())
        self.assertEqual(bases(union([(1, 5), (3, 9), (9, 10)])), 9)
        with self.assertRaises(ValueError):
            structure.closed(0, 3)

    def test_frozen_panel_and_bins(self):
        model = structure.models()
        targets = pre.build_target_regions("hg38", "chr", 50_000)
        count = 0
        for name, (chrom, a, b) in sw20.GENES.items():
            target = targets[name.lower()]
            self.assertEqual((chrom, a-1, b), (target.chrom, target.start, target.end))
            self.assertEqual(model[0][name], (a-1,b))
            self.assertNotEqual(f"{a}-{b}", model[1][name]["v49_1based_inclusive"])
            bins = [(j,j+20000) for j in range((a-1)//20000*20000,b,20000)]
            spans = intersect(((a-1,b),), bins)
            self.assertEqual(bases(spans), b-a+1)
            count += len(spans)
        self.assertEqual(count, 28)
        self.assertEqual(sum(map(len, model[2].values())), 77)

    def test_independent_reading_frames_and_unavailable(self):
        items = list(structure.from_intervals(prepare.ROOT.parent/"examples/intervals.csv"))
        model = structure.models()
        rows = list(structure.annotate(model, *items[0]))
        self.assertEqual([(r["product"], r["CDS_overlap_bp"]) for r in rows],
                         [("p16INK4a",468), ("p14ARF",203)])
        self.assertIsNone(next(structure.annotate(model, *items[1]))["CDS_overlap_bp"])
        self.assertIsNone(next(structure.annotate(model, *items[0][:2], "PRE_fallback", items[0][-1]))["CDS_overlap_bp"])

    def test_gaps_and_open_bounds(self):
        ev = Evidence("test", (1,9), ((0,10),), ((1,3),(7,9)), "SW20", "broad", False)
        self.assertEqual(ev.measure(((0,10),))["uncertain_bp"], 6)
        bins = [(j, j+20000, .5 if j < 800000 else 1.) for j in range(0,1000000,20000)]
        result = structure.broad("test",(0,1000000),bins,"SW20",.75,1000000,True)
        self.assertEqual(bases(result.support),800000)
        self.assertEqual(context.size_category(1000000,.1,1000000,.5), "Focal")
        self.assertEqual(context.size_category(1000000,.5,1000000,.5), "Arm-level")

    def test_breakpoint_guard(self):
        starts = np.arange(31)*20000 + 1
        p = np.ones(31)
        p[16:] = .5
        candidate, guard = hf.guards(p, np.ones(31), np.ones(31, bool), starts, starts+19999)
        self.assertTrue(candidate[15] and guard[5] and guard[25])

    def test_reference_mismatch(self):
        with self.assertRaises(ValueError):
            prepare.check("genes.csv", b"changed")


class InputTest(unittest.TestCase):
    def test_bad_manifest(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"samples.csv"
            header = "sample_id,cohort,bam,bai,sw20_target,sw20_donor\n"
            for key, switch in [("../bad","true"), ("NA","true"), ("test","yes")]:
                path.write_text(header+f"{key},tumour,samples.csv,samples.csv,{switch},false\n")
                with self.assertRaises(ValueError):
                    bam.manifest(path)

    def test_autosomal_weighting(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"coverage.tsv"
            with path.open("w") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(["#rname","startpos","endpos","meandepth","covbases"])
                for i in range(1,23):
                    writer.writerow([f"chr{i}",1,100000000 if i<22 else qc.GRCH38_AUTOSOMAL_BP-2100000000,
                                     4 if i==1 else 0,0])
                writer.writerow(["chrX",1,100,500,0])
            self.assertEqual(qc.coverage(path)["mean_autosomal_depth_x"],400000000/qc.GRCH38_AUTOSOMAL_BP)
