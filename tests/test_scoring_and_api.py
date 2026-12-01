"""Regression and edge-case tests for the AMPscan scoring pipeline and FastAPI service."""

from __future__ import annotations

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import torch
from fastapi.testclient import TestClient

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "services" / "predict_api"))

from features import CNN1DMasked, featurize_one, hydrophobic_moment, hydrophobic_moment_v2  # noqa: E402
from main import app  # noqa: E402
from scoring import get_artifacts, preprocess  # noqa: E402

MAGAININ2 = "GIGKFLHSAKKFGKAFVGEIMNS"
LL37 = "LLGDFFRKSKEKIGKEFKRIVQRIKDFLRNLVPRTES"


class TestScoringAndAPI(unittest.TestCase):
    def test_preprocess_rejects_multi_fasta(self) -> None:
        multi = f">seq1\n{MAGAININ2}\n>seq2\n{LL37}\n"
        seq, errs = preprocess(multi)
        self.assertIsNone(seq)
        self.assertTrue(any("multiple FASTA" in e for e in errs), errs)

    def test_preprocess_maps_ambiguous_and_strips_stop(self) -> None:
        seq, errs = preprocess(">demo\n GIGKFL*BZUOJ \n")
        self.assertEqual(errs, [])
        self.assertEqual(seq, "GIGKFLXXXXX")

    def test_preprocess_length_bounds(self) -> None:
        self.assertIsNone(preprocess("ACDE")[0])
        self.assertEqual(preprocess("ACDEF")[0], "ACDEF")
        self.assertEqual(preprocess("A" * 100)[0], "A" * 100)
        seq_101, errs_101 = preprocess("A" * 101)
        self.assertIsNone(seq_101)
        self.assertTrue(any("/scan" in e for e in errs_101), errs_101)

    def test_api_predict_batch_scan_explain(self) -> None:
        with TestClient(app) as client:
            r_single = client.post("/predict", json={"sequence": MAGAININ2}).json()
            self.assertTrue(r_single["valid"])
            self.assertEqual(r_single["primary"]["label"], "AMP")

            r_multi = client.post(
                "/predict",
                json={"sequence": f">a\n{MAGAININ2}\n>b\n{LL37}\n"},
            ).json()
            self.assertFalse(r_multi["valid"])
            self.assertTrue(any("multiple FASTA" in e for e in r_multi["errors"]))

            r_batch = client.post(
                "/predict-batch",
                json={"sequences": [{"id": "m2", "sequence": MAGAININ2}]},
            ).json()
            self.assertEqual(r_batch["n_valid"], 1)
            self.assertLess(abs(r_batch["results"][0]["primary"]["p_amp"] - r_single["primary"]["p_amp"]), 1e-6)

            r_exp = client.post("/explain", json={"sequence": MAGAININ2}).json()
            self.assertTrue(r_exp["valid"])
            self.assertEqual(len(r_exp["residues"]), len(MAGAININ2))

    def test_rf_n_jobs_one_and_cnn_device_consistency(self) -> None:
        art = get_artifacts()
        self.assertEqual(art.rf.n_jobs, 1)
        p_single = art.rf_calibrated(MAGAININ2)[1]
        p_many = float(art.rf_calibrated_many([MAGAININ2])[0])
        self.assertLess(abs(p_single - p_many), 1e-7)

        c_single = art.cnn_calibrated(MAGAININ2)[1]
        c_many = float(art.cnn_calibrated_many([MAGAININ2])[0])
        self.assertLess(abs(c_single - c_many), 1e-6)

    def test_v2_features_and_hmoment_phase_preservation(self) -> None:
        # Without 'X', v1 and v2 hydrophobic moment must match exactly
        self.assertAlmostEqual(hydrophobic_moment(MAGAININ2), hydrophobic_moment_v2(MAGAININ2), places=12)
        # With 'X' at position 1, v2 preserves phase of downstream residues vs 'A' placeholder
        s_x = "GXGKFLHSAKK"
        self.assertNotAlmostEqual(hydrophobic_moment(s_x), hydrophobic_moment_v2(s_x), places=4)
        self.assertEqual(featurize_one(MAGAININ2, include_length=True).shape, (425,))
        self.assertEqual(featurize_one(MAGAININ2, include_length=False, v2_hmoment=True).shape, (424,))

    def test_cnn1d_masked_ignores_padding(self) -> None:
        model = CNN1DMasked(dropout=0.0).eval()
        idx_pad = torch.full((1, 100), -1, dtype=torch.long)
        with torch.no_grad():
            out_pad = float(model(idx_pad).item())
            expected_bias = float(model.head(torch.zeros((1, 128))).item())
        self.assertAlmostEqual(out_pad, expected_bias, places=6)

    def test_api_scan_bounds_and_explain_train_warning(self) -> None:
        with TestClient(app) as client:
            r_big = client.post("/scan", json={"sequence": "A" * 20000, "window": 100, "step": 1}).json()
            self.assertFalse(r_big["valid"])
            self.assertEqual(r_big["windows"], [])
            self.assertEqual(r_big["n_windows"], 19901)

            r_ind = client.post(
                "/scan",
                json={"sequence": f">r1\n{MAGAININ2}\n >r2\n{LL37}", "window": 10, "step": 1},
            ).json()
            self.assertTrue(r_ind["valid"])
            self.assertEqual(r_ind["sequence_length"], len(MAGAININ2))

            # Non-canonical exact train peptide must also trigger train_set_warning
            from scoring import get_train_index

            idx = get_train_index()
            non_canon = next(
                s for s in idx.exact if 10 <= len(s) <= 30 and s not in {MAGAININ2, LL37}
            )
            r_exp = client.post("/explain", json={"sequence": non_canon}).json()
            self.assertTrue(r_exp["train_set_warning"])
            self.assertIsNotNone(r_exp["matched_train_id"])

    def test_cli_ampscan_row_order_and_exit_code(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            fa = Path(td) / "mix.fasta"
            fa.write_text(f">valid_1\n{MAGAININ2}\n>invalid_2\nACDE\n>valid_3\n{LL37}\n")
            res = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / "ampscan"), "predict", str(fa), "--no-cnn"],
                capture_output=True,
                text=True,
                check=True,
            )
            row_ids = [ln.split("\t")[0] for ln in res.stdout.splitlines()[1:] if ln.strip()]
            self.assertEqual(row_ids, ["valid_1", "invalid_2", "valid_3"])

        no_arg = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "ampscan"), "predict"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(no_arg.returncode, 2)


if __name__ == "__main__":
    unittest.main(verbosity=2)
