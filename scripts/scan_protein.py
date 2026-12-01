#!/usr/bin/env python3
"""Slide the locked AMPscan RF along a protein. Window scores, not a protein-level AMP call.

AmpGram-style scanning using OUR frozen forest, not the R AmpGram model.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "services" / "predict_api"))

from scoring import SCAN_NOTE, get_artifacts, normalize_aa, scan_protein  # noqa: E402


def parse_fasta(path: Path) -> list[tuple[str, str]]:
    recs: list[tuple[str, str]] = []
    hdr: str | None = None
    buf: list[str] = []
    text = path.read_text(encoding="utf-8", errors="replace")
    if not text.strip():
        return []
    if not text.lstrip().startswith(">"):
        seq = "".join(text.split())
        return [("seq1", seq)] if seq else []
    for line in text.splitlines():
        line = line.rstrip("\n")
        if line.lstrip().startswith(">"):
            if hdr is not None:
                parts = hdr.split()
                recs.append((parts[0] if parts else f"seq_{len(recs) + 1}", "".join(buf)))
            hdr, buf = line.lstrip()[1:], []
        else:
            buf.append(line.strip())
    if hdr is not None:
        parts = hdr.split()
        recs.append((parts[0] if parts else f"seq_{len(recs) + 1}", "".join(buf)))
    return recs


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Locked RF sliding window. Does NOT classify the full protein as AMP."
    )
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--window", type=int, default=25)
    ap.add_argument("--step", type=int, default=1)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    if not (5 <= args.window <= 100):
        raise SystemExit("window must be 5–100 (RF input range)")
    if args.step < 1:
        raise SystemExit("step must be >= 1")

    art = get_artifacts(load_cnn=False)
    recs = parse_fasta(Path(args.fasta))
    if not recs:
        raise SystemExit(f"scan_protein: no sequences found in {args.fasta}")
    rows: list[dict] = []
    skipped = 0
    invalid = 0
    for pid, raw in recs:
        s, errors = normalize_aa(raw, first_record=False)
        if errors or not s:
            invalid += 1
            continue
        if len(s) < args.window:
            skipped += 1
            continue
        res = scan_protein(s, args.window, args.step, art)
        for w in res["windows"]:
            rows.append(
                {
                    "protein_id": pid,
                    "protein_len": len(s),
                    "start": w["start"],
                    "end": w["end"],
                    "window": args.window,
                    "seq": w["seq"],
                    "p_ampscan_rf": w["p_amp"],
                    "note": SCAN_NOTE,
                }
            )
    cols = ["protein_id", "protein_len", "start", "end", "window", "seq", "p_ampscan_rf", "note"]
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=cols).to_csv(out, index=False)
    print(
        f"wrote {out} windows={len(rows)} proteins={len(recs)} skipped_short={skipped} invalid={invalid} "
        f"(window={args.window} step={args.step})",
        flush=True,
    )


if __name__ == "__main__":
    main()
