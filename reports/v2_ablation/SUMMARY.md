# AMPscan v1.1 vs v2 (Strict MMseqs2 + Masked CNN + Logit-Platt) Ablation Report

- **v1.1**: Trained on `data/splits/train.fasta` (14,904 seqs; pos median 20 aa vs neg median 61 aa; 425-D with raw `length`; unmasked `CNN1D`).
- **v2**: Trained on `data/splits_v2/train.fasta` (4,990 seqs; strict MMseqs2 `--cov-mode 1 & 2` isolated, mixed-cluster quarantined, 5-aa bin length-matched; 424-D without `length` + `hydrophobic_moment_v2` + logit-space Platt + `CNN1DMasked`).
- **Metrics**: Computed uniformly via `scripts/benchmark/metrics_engine.py` (`macro_f1`, `ece_15`, `mcc`, `brier`) to match `locked_metrics.py`.

| Benchmark | Model | N | ROC-AUC | PR-AUC | Macro-F1 | Accuracy | ECE-15 | MCC |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `v1_homology_test` | `v1.1_rf_425d` | 3230 | 0.9515 | 0.9542 | 0.8765 | 0.8765 | 0.0235 | 0.7529 |
| `v1_homology_test` | `v2_rf_424d_debiased` | 3230 | 0.9048 | 0.9091 | 0.8207 | 0.8207 | 0.0350 | 0.6415 |
| `v1_homology_test` | `v1.1_cnn` | 3230 | 0.9424 | 0.9465 | 0.8648 | 0.8650 | 0.0403 | 0.7316 |
| `v1_homology_test` | `v2_cnn_masked` | 3230 | 0.9072 | 0.9097 | 0.8331 | 0.8331 | 0.0367 | 0.6663 |
| `v2_strict_length_matched_test` | `v1.1_rf_425d` | 544 | 0.7959 | 0.8347 | 0.6829 | 0.6857 | 0.1509 | 0.3780 |
| `v2_strict_length_matched_test` | `v2_rf_424d_debiased` | 544 | 0.8335 | 0.8544 | 0.7461 | 0.7463 | 0.0513 | 0.4935 |
| `v2_strict_length_matched_test` | `v1.1_cnn` | 544 | 0.8127 | 0.8416 | 0.6937 | 0.6985 | 0.1509 | 0.4101 |
| `v2_strict_length_matched_test` | `v2_cnn_masked` | 544 | 0.8107 | 0.8397 | 0.7279 | 0.7279 | 0.0727 | 0.4559 |
| `cohort_2b_fair_ood` | `v1.1_rf_425d` | 22380 | 0.9030 | 0.9205 | 0.6045 | 0.6449 | 0.2767 | 0.3765 |
| `cohort_2b_fair_ood` | `v2_rf_424d_debiased` | 22380 | 0.9023 | 0.9171 | 0.7593 | 0.7646 | 0.1407 | 0.5540 |
| `cohort_2b_fair_ood` | `v1.1_cnn` | 22380 | 0.8894 | 0.9117 | 0.5635 | 0.6163 | 0.3044 | 0.3236 |
| `cohort_2b_fair_ood` | `v2_cnn_masked` | 22380 | 0.8835 | 0.9010 | 0.7278 | 0.7365 | 0.1783 | 0.5066 |
| `cohort_2b_DAA0` | `v1.1_rf_425d` | 21027 | 0.8983 | 0.9094 | 0.5916 | 0.6228 | 0.2974 | 0.3632 |
| `cohort_2b_DAA0` | `v2_rf_424d_debiased` | 21027 | 0.9047 | 0.9113 | 0.7543 | 0.7568 | 0.1610 | 0.5517 |
| `cohort_2b_DAA0` | `v1.1_cnn` | 21027 | 0.8795 | 0.8934 | 0.5497 | 0.5919 | 0.3255 | 0.3093 |
| `cohort_2b_DAA0` | `v2_cnn_masked` | 21027 | 0.8741 | 0.8808 | 0.7172 | 0.7219 | 0.1938 | 0.4914 |
| `cohort_2b_DAA1` | `v1.1_rf_425d` | 12543 | 0.9374 | 0.7649 | 0.3759 | 0.3970 | 0.5489 | 0.2141 |
| `cohort_2b_DAA1` | `v2_rf_424d_debiased` | 12543 | 0.8842 | 0.6630 | 0.5530 | 0.6454 | 0.3703 | 0.3134 |
| `cohort_2b_DAA1` | `v1.1_cnn` | 12543 | 0.9614 | 0.8863 | 0.3353 | 0.3469 | 0.5901 | 0.1913 |
| `cohort_2b_DAA1` | `v2_cnn_masked` | 12543 | 0.9514 | 0.8518 | 0.5284 | 0.6014 | 0.4311 | 0.3235 |
