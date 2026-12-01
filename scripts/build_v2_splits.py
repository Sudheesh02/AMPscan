#!/usr/bin/env python3
"""Build strict MMseqs2 homology-isolated, length-matched v2 splits.

Fixes all v2 split issues:
1. Clusters ALL candidates (including extra AMPlify negatives) with MMseqs2 at
   --min-seq-id 0.3 -c 0.8 --cov-mode 1 -s 7.5 so 0 homologs leak across splits.
2. Quarantines mixed-label clusters (both AMP and non-AMP in same >=30% cluster).
3. Runs bidirectional MMseqs2 (--cov-mode 2 and 1) against DBAASP OOD cohorts
   (cohort2, cohort2b_fair) so v2 train/val/test have 0 homolog overlap with OOD.
4. Shuffles positives before 5-aa bin length-matching (removes ID-order bias).
"""

from __future__ import annotations

import argparse
import json
import random
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SPLITS_V1 = ROOT / "data" / "splits"
SPLITS_V2 = ROOT / "data" / "splits_v2"
RAW_DIR = ROOT / "data" / "raw"
OOD_DIR = SPLITS_V1 / "dbaasp_ood"
MMSEQS = Path(shutil.which("mmseqs") or "/home/sudheesh02/miniforge3/envs/amp-data/bin/mmseqs")

AA20X = set("ACDEFGHIKLMNPQRSTVWXY")
MAP = str.maketrans({"B": "X", "Z": "X", "U": "X", "O": "X", "J": "X"})
SEED = 42


def parse_fasta(path: Path) -> list[tuple[str, str]]:
    if not path.is_file():
        return []
    recs: list[tuple[str, str]] = []
    hdr: str | None = None
    buf: list[str] = []
    with path.open(encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(buf).replace("*", "").strip().upper().translate(MAP)))
                hdr = line[1:].strip()
                buf = []
            else:
                buf.append(line.strip())
    if hdr is not None:
        recs.append((hdr, "".join(buf).replace("*", "").strip().upper().translate(MAP)))
    return recs


def valid_seq(seq: str) -> bool:
    return 5 <= len(seq) <= 100 and all(c in AA20X for c in seq)


def write_fasta(path: Path, recs: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        for hdr, seq in recs:
            f.write(f">{hdr}\n{seq}\n")


def length_bin(seq: str) -> int:
    return (len(seq) - 5) // 5


def mmseqs_search_hits(query_fa: Path, target_fa: Path, cov_mode: int, tmp_dir: Path) -> set[str]:
    tmp_dir.mkdir(parents=True, exist_ok=True)
    out_m8 = tmp_dir / f"hits_{cov_mode}.m8"
    work = tmp_dir / f"work_{cov_mode}"
    subprocess.run(
        [
            str(MMSEQS), "easy-search", str(query_fa), str(target_fa), str(out_m8), str(work),
            "--min-seq-id", "0.3", "-c", "0.8", "--cov-mode", str(cov_mode), "-s", "7.5", "-e", "10", "--max-seqs", "10000", "--threads", "4",
        ],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    if not out_m8.is_file():
        return set()
    return {ln.split("\t")[0] for ln in out_m8.read_text(encoding="utf-8").splitlines() if ln.strip()}


def verify_splits(splits_dir: Path, ood_seqs: set[str]) -> dict:
    stats: dict = {}
    seen_by_split: dict[str, set[str]] = {}
    for split in ("train", "val", "test"):
        recs = parse_fasta(splits_dir / f"{split}.fasta")
        pos = [s for h, s in recs if "LABEL=1" in h]
        neg = [s for h, s in recs if "LABEL=0" in h]
        seen_by_split[split] = {s for _, s in recs}
        med_pos = float(np.median([len(s) for s in pos])) if pos else 0.0
        med_neg = float(np.median([len(s) for s in neg])) if neg else 0.0
        if abs(med_pos - med_neg) > 2.0:
            raise AssertionError(f"{split}: median length mismatch pos={med_pos} vs neg={med_neg}")
        ood_hit = len(seen_by_split[split] & ood_seqs)
        if ood_hit:
            raise AssertionError(f"{split}: {ood_hit} sequences overlap with DBAASP OOD cohorts")
        stats[split] = {
            "n": len(recs),
            "n_pos": len(pos),
            "n_neg": len(neg),
            "median_len_pos": med_pos,
            "median_len_neg": med_neg,
        }
    for a, b in (("train", "val"), ("train", "test"), ("val", "test")):
        ov = len(seen_by_split[a] & seen_by_split[b])
        if ov:
            raise AssertionError(f"overlap between {a} and {b}: {ov}")

    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        for cov_mode in (1, 2):
            hits = mmseqs_search_hits(splits_dir / "test.fasta", splits_dir / "train.fasta", cov_mode, tdp / f"t{cov_mode}")
            if hits:
                raise AssertionError(f"MMseqs2 cov_mode={cov_mode} leakage between v2 test and train: {len(hits)} hits")
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description="Build strict MMseqs2 length-matched v2 homology splits")
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args()

    ood_recs: list[tuple[str, str]] = []
    ood_seqs: set[str] = set()
    for name in ("cohort2.fasta", "cohort2b_fair.fasta"):
        for hdr, seq in parse_fasta(OOD_DIR / name):
            ood_seqs.add(seq)
            ood_recs.append((hdr.split()[0], seq))

    if args.verify_only:
        stats = verify_splits(SPLITS_V2, ood_seqs)
        print(json.dumps(stats, indent=2))
        return

    rng = random.Random(SEED)

    # 1. Collect deduplicated candidate pool (v1 splits + extra AMPlify negatives)
    candidates: dict[str, tuple[str, str, int, str | None]] = {}
    used_seqs: set[str] = set(ood_seqs)

    for split in ("train", "val", "test"):
        for hdr, seq in parse_fasta(SPLITS_V1 / f"{split}.fasta"):
            if not valid_seq(seq) or seq in used_seqs:
                continue
            used_seqs.add(seq)
            sid = hdr.split()[0]
            label = 1 if "LABEL=1" in hdr else 0
            candidates[sid] = (hdr, seq, label, split)

    for fname in ("AMPlify_non_AMP_train_imbalanced.fa", "AMPlify_non_AMP_test_imbalanced.fa"):
        for hdr, seq in parse_fasta(RAW_DIR / fname):
            if not valid_seq(seq) or seq in used_seqs:
                continue
            used_seqs.add(seq)
            tid = hdr.split()[0]
            sid = f"NEG_AMPLIFY_{tid}"
            if sid in candidates:
                sid = f"{sid}_{len(candidates)}"
            candidates[sid] = (f"{sid} LABEL=0", seq, 0, None)

    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        cand_fa = tdp / "candidates.fasta"
        ood_fa = tdp / "ood.fasta"
        write_fasta(cand_fa, [(sid, rec[1]) for sid, rec in candidates.items()])
        write_fasta(ood_fa, ood_recs)

        # 2. Remove any candidate with >=30% ID to DBAASP OOD cohorts (cov_mode 1 and 2)
        ood_leaked: set[str] = set()
        for cm in (1, 2):
            ood_leaked |= mmseqs_search_hits(cand_fa, ood_fa, cm, tdp / f"ood_{cm}")
        clean_ids = [sid for sid in candidates if sid not in ood_leaked]

        clean_fa = tdp / "clean.fasta"
        write_fasta(clean_fa, [(sid, candidates[sid][1]) for sid in clean_ids])

        # 3. Cluster clean candidates with MMseqs2 at >=30% ID, 80% coverage (cov_mode 1)
        clu_prefix = tdp / "clu"
        subprocess.run(
            [
                str(MMSEQS), "easy-cluster", str(clean_fa), str(clu_prefix), str(tdp / "clu_tmp"),
                "--min-seq-id", "0.3", "-c", "0.8", "--cov-mode", "1", "-s", "7.5", "--threads", "4",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        clusters: dict[str, list[str]] = defaultdict(list)
        for line in (tdp / "clu_cluster.tsv").read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            rep, mem = line.split("\t")[:2]
            clusters[rep].append(mem)

    # 4. Quarantine mixed-label clusters and assign pure clusters to train/val/test
    split_recs: dict[str, list[tuple[str, str, int]]] = {"train": [], "val": [], "test": []}
    n_mixed_clusters = 0
    n_mixed_seqs = 0

    pure_pos_clusters: list[list[str]] = []
    pure_neg_clusters: list[list[str]] = []

    for rep, members in clusters.items():
        labels = {candidates[m][2] for m in members}
        if len(labels) > 1:
            n_mixed_clusters += 1
            n_mixed_seqs += len(members)
            continue
        lbl = next(iter(labels))
        # Preserve v1 split if all v1 members agree; otherwise assign deterministically
        v1_folds = {candidates[m][3] for m in members if candidates[m][3] is not None}
        if len(v1_folds) == 1:
            fold = next(iter(v1_folds))
            for m in members:
                hdr, seq, _, _ = candidates[m]
                split_recs[fold].append((hdr, seq, lbl))
        elif len(v1_folds) > 1:
            # Cluster spans multiple v1 folds (due to greedy re-clustering): keep in train only if pure?
            # Safer: assign whole cluster to largest v1 fold, or drop cross-fold ties to avoid leakage
            counts = defaultdict(int)
            for m in members:
                if candidates[m][3] is not None:
                    counts[candidates[m][3]] += 1
            fold = max(counts.items(), key=lambda kv: (kv[1], kv[0]))[0]
            for m in members:
                hdr, seq, _, _ = candidates[m]
                split_recs[fold].append((hdr, seq, lbl))
        else:
            if lbl == 1:
                pure_pos_clusters.append(members)
            else:
                pure_neg_clusters.append(members)

    for cl_list in (pure_pos_clusters, pure_neg_clusters):
        rng.shuffle(cl_list)
        total_mems = sum(len(c) for c in cl_list)
        tr_cut = int(0.70 * total_mems)
        va_cut = int(0.85 * total_mems)
        acc = 0
        for cl in cl_list:
            fold = "train" if acc < tr_cut else ("val" if acc < va_cut else "test")
            for m in cl:
                hdr, seq, lbl, _ = candidates[m]
                split_recs[fold].append((hdr, seq, lbl))
            acc += len(cl)

    # 4b. Prune any residual greedy-cluster boundary homologs across train / val / test
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        tr_fa = tdp / "tr.fasta"
        va_fa = tdp / "va.fasta"
        te_fa = tdp / "te.fasta"
        write_fasta(tr_fa, [(h.split()[0], s) for h, s, _ in split_recs["train"]])
        write_fasta(va_fa, [(h.split()[0], s) for h, s, _ in split_recs["val"]])
        write_fasta(te_fa, [(h.split()[0], s) for h, s, _ in split_recs["test"]])

        va_drop: set[str] = set()
        te_drop: set[str] = set()
        for cm in (1, 2):
            va_drop |= mmseqs_search_hits(va_fa, tr_fa, cm, tdp / f"va_tr_{cm}")
            te_drop |= mmseqs_search_hits(te_fa, tr_fa, cm, tdp / f"te_tr_{cm}")
            te_drop |= mmseqs_search_hits(te_fa, va_fa, cm, tdp / f"te_va_{cm}")

        split_recs["val"] = [r for r in split_recs["val"] if r[0].split()[0] not in va_drop]
        split_recs["test"] = [r for r in split_recs["test"] if r[0].split()[0] not in te_drop]

    # 5. Match negatives 1:1 to positives in 5-aa length bins per split (with shuffled p_list)
    for split in ("train", "val", "test"):
        pos_bins: dict[int, list[tuple[str, str]]] = defaultdict(list)
        neg_bins: dict[int, list[tuple[str, str]]] = defaultdict(list)
        for hdr, seq, lbl in split_recs[split]:
            if lbl == 1:
                pos_bins[length_bin(seq)].append((hdr, seq))
            else:
                neg_bins[length_bin(seq)].append((hdr, seq))

        matched: list[tuple[str, str]] = []
        for b in sorted(pos_bins):
            p_list = pos_bins[b]
            n_list = neg_bins[b]
            rng.shuffle(p_list)
            rng.shuffle(n_list)
            k = min(len(p_list), len(n_list))
            matched.extend(p_list[:k])
            matched.extend(n_list[:k])

        rng.shuffle(matched)
        write_fasta(SPLITS_V2 / f"{split}.fasta", matched)

    # 6. Final post-binning MMseqs2 verify-and-prune loop so 0 hits remain on exact output FASTAs
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        for pass_i in range(3):
            leaked_te: set[str] = set()
            for cm in (1, 2):
                leaked_te |= mmseqs_search_hits(
                    SPLITS_V2 / "test.fasta", SPLITS_V2 / "train.fasta", cm, tdp / f"p{pass_i}_c{cm}"
                )
            if not leaked_te:
                break
            te_recs = parse_fasta(SPLITS_V2 / "test.fasta")
            pos_bins: dict[int, list[tuple[str, str]]] = defaultdict(list)
            neg_bins: dict[int, list[tuple[str, str]]] = defaultdict(list)
            for hdr, seq in te_recs:
                if hdr.split()[0] in leaked_te:
                    continue
                if "LABEL=1" in hdr:
                    pos_bins[length_bin(seq)].append((hdr, seq))
                else:
                    neg_bins[length_bin(seq)].append((hdr, seq))
            rebalanced: list[tuple[str, str]] = []
            for b in sorted(pos_bins):
                k = min(len(pos_bins[b]), len(neg_bins[b]))
                rebalanced.extend(pos_bins[b][:k])
                rebalanced.extend(neg_bins[b][:k])
            rng.shuffle(rebalanced)
            write_fasta(SPLITS_V2 / "test.fasta", rebalanced)

    stats = verify_splits(SPLITS_V2, ood_seqs)
    meta = {
        "kind": "strict_mmseqs2_length_matched_v2",
        "seed": SEED,
        "bin_width_aa": 5,
        "ood_homologs_removed": len(ood_leaked),
        "mixed_clusters_quarantined": n_mixed_clusters,
        "mixed_seqs_quarantined": n_mixed_seqs,
        "assertions_passed": True,
        "splits": stats,
    }
    (SPLITS_V2 / "split_stats_v2.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
