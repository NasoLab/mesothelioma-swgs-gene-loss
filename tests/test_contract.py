from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd
import pysam

from swgs import pre, sw20
from swgs.call_six_gene import INPUT_FIELDS, call, parameters
from swgs.hf import ReferenceBin, guard_values, project
from swgs.validation import summarize


class CallerContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bank = pd.DataFrame([
            dict(sample_id=f"reference_{i}", gene=g, PRE_exact_ratio=1., HF_exact_ratio=1.,
                 PRE_flank=1., PRE_arm=1., native_gene_bin_PRE_median=1.)
            for i in range(46) for g in parameters()["genes"]
        ])
        cls.template = dict.fromkeys(INPUT_FIELDS, "")
        cls.template.update(sample_id="synthetic", gene="MTAP", cohort="tumour",
                            PRE_exact_ratio=.65, SW20_exact_ratio=.95, HF_exact_ratio=.65,
                            raw_mean_coverage=2., PRE_measurement_status="available", PRE_QC="{}",
                            PRE_flank=.8, PRE_arm=1., flank_left_n=10, flank_right_n=10,
                            native_gene_bin_PRE_median=.8, native_gene_bin_n=4,
                            HF_measurement_status="available", HF_guardrail_status="complete",
                            SW20_canonical_ratio=.91, SW20_gene_evidence_strength="no_paired_depression",
                            SW20_reference_status="valid", SW20_measurement_geometry_support="high_geometry_support",
                            SW20_measurement_concordance="concordant", donor_count=1,
                            technical_QC_status="warning", QC_warnings="SW20_one_donor")

    def result(self, **overrides):
        return call(pd.DataFrame([self.template | overrides]), self.bank).iloc[0]

    def test_paired_and_one_donor(self):
        row = self.result(SW20_exact_ratio=.6, SW20_canonical_ratio=.7,
                          SW20_gene_evidence_strength="strong_concordant_depression")
        self.assertEqual((row.prediction, row.route), ("LOSS", "SW20_primary"))
        self.assertTrue(row.QC_review_flag)

    def test_rescue_gate(self):
        self.assertEqual(self.result().route, "attenuation_rescue")
        self.assertEqual(self.result(SW20_exact_ratio=.65*2**.39).prediction, "NO_LOSS")
        self.assertEqual(self.result(SW20_exact_ratio=.65*2**.41).prediction, "LOSS")
        self.assertEqual(self.result(PRE_flank=1., native_gene_bin_PRE_median=1.).prediction, "NO_LOSS")
        self.assertTrue(self.result(HF_measurement_status="unavailable").rescue_unassessed)

    def test_fallback_and_missingness(self):
        for donors in (0, np.nan):
            row = self.result(donor_count=donors, PRE_exact_ratio=.75)
            self.assertEqual((row.prediction, row.route), ("LOSS", "PRE_fallback"))
            self.assertEqual(self.result(donor_count=donors, PRE_exact_ratio=np.nextafter(.75, np.inf)).prediction,
                             "NO_LOSS")
            self.assertTrue(pd.isna(self.result(donor_count=donors, PRE_flank=np.nan).prediction))
            self.assertEqual(self.result(donor_count=donors, PRE_flank=np.nan, PRE_exact_ratio=.9).prediction,
                             "NO_LOSS")
        self.assertTrue(pd.isna(self.result(donor_count=0, PRE_QC='{"measurement_valid":false}').prediction))

    def test_assay_isolation_and_summary(self):
        row = self.result(assay_binary_label=0, pathology="retained")
        self.assertEqual(row.prediction, self.result().prediction)
        labels = pd.DataFrame([dict(sample_id="synthetic", gene="MTAP", assay="IHC", assay_binary_label="1"),
                               dict(sample_id="unavailable", gene="MTAP", assay="IHC", assay_binary_label="0")])
        report = summarize(row.to_frame().T, labels).iloc[0]
        self.assertEqual((report.n_definitive, report.n_decided, report.agreement), (2, 1, "1/1"))

    def test_bank_membership(self):
        frame = pd.DataFrame([self.template | {"sample_id": "reference_1", "cohort": "normal"}])
        self.assertEqual(call(frame, self.bank).normal_reference_n.iat[0], 45)
        with self.assertRaises(ValueError):
            call(frame, self.bank.iloc[:-1])


class GuardContract(unittest.TestCase):
    def test_denominator_bounds_and_donor_weight(self):
        total = 260
        ratios = np.ones(total)
        ratios[125:129] = [.25, 4., np.nextafter(.25, 0), np.nextafter(4., np.inf)]
        bins = [ReferenceBin("chr1", j*20_000+1, (j+1)*20_000, "p", False, 1., ratio)
                for j, ratio in enumerate(ratios)]
        original = np.full(total, 9.)
        matrix = np.ones((2, total))
        matrix[0, 129] = 0
        result = guard_values(original, bins, donor_ids=["a", "b"], donor_weights=[1., .49],
                              donor_scaled_coverage=matrix)
        np.testing.assert_array_equal(result["reference_reliable"][125:130], [True, True, False, False, False])
        np.testing.assert_array_equal(result["SW20_HF_v2"][125:127], original[125:127])

    def test_full_projection_or_unavailable(self):
        denom, value, reason = project(.6, [25, 75], [1., 2.], [True, True], 100)
        self.assertEqual((denom, value, reason), (1.75, .6/1.75, "complete"))
        self.assertTrue(np.isnan(project(.6, [25, 75], [1., 2.], [True, False], 100)[1]))


class CoverageContract(unittest.TestCase):
    def test_bam_base_count_and_record_filters(self):
        with TemporaryDirectory() as temp:
            path = Path(temp) / "filters.bam"
            header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100}]}
            with pysam.AlignmentFile(path, "wb", header=header) as bam:
                for i, (flag, mapq) in enumerate([(0, 20), (0, 19), (0x100, 60), (0x200, 60),
                                                (0x400, 60), (0x800, 60)]):
                    read = pysam.AlignedSegment(bam.header)
                    read.query_name = f"synthetic_{i}"
                    read.reference_id = 0
                    read.reference_start = 7
                    read.mapping_quality = mapq
                    read.flag = flag
                    read.cigarstring = "5M"
                    read.query_sequence = "ACGTN"
                    read.query_qualities = [0] * 5
                    bam.write(read)
            pysam.index(str(path))
            with pysam.AlignmentFile(path, "rb") as bam:
                self.assertEqual(pre.region_mean_coverage(bam, pre.Region("locus", "chr1", 0, 100), 20), .04)
                self.assertEqual(sw20.coverage_for_chromosome(bam, "chr1", np.array([0]), np.array([100]))[0], .04)


if __name__ == "__main__":
    unittest.main()
