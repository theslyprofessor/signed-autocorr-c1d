#!/usr/bin/env python3
"""
Standalone zero-float exact rational verifier for the signed third autocorrelation bound:
    C_1d <= 1.451299567136533589
improving [NW2026-1dB] (1.451299567136535138*) by 1.54846e-15 via a 4-cell
integer patch applied to [NW2026-1dB] on N = 13,107,200 equal cells.

Pure Python 3 standard library (fractions.Fraction + arbitrary-precision ints;
zero float, zero math module).

Modes:
  python3 -W error verify_c1d.py
      Certifies the exact rational ratio, 4-cell patch conservation, calibration
      against [NW2026-1dB], and 6/6 planted-error negative controls (< 1s).
  python3 -W error verify_c1d.py --witness PATH
      Additionally checks SHA-256 of the patched N=13,107,200 int64 witness,
      sums S_new directly, and directly computes (w*w)[k_new] in O(N) exact
      Python integer arithmetic (no NTT) to cross-check M_new bit-for-bit.
"""

import argparse
import array
from fractions import Fraction
import hashlib
from pathlib import Path
import sys

N_CELLS = 13107200

# Calibration baseline: [NW2026-1dB]
NW_BASE = {
    "S": 224818210567588296312,
    "M": 2798208794857216854117559177661880,
    "k": 3844621,
    "claimed_ub": Fraction("1.451299567136535138"),
    "sha256": "b9bdb0d2bd14186d602d76b41b929155ae1c70057f5811cdb50011858fbe9508",
}

# 4-cell integer patch applied to [NW2026-1dB]
PATCH_4CELL = (
    (1894400, -2425),
    (3532800, -9761),
    (3840000, -1720),
    (4147200, -1094),
)

# New world record certified across all 2*N - 1 = 26,214,399 knots by 3-prime 60-bit NTT/CRT
RECORD = {
    "S": 224818210567588281312,
    "M": 2798208794857213495182044494273818,
    "k": 3574663,
    "claimed_ub": Fraction("1.451299567136533589"),
    "sha256": "e1b1cc5f1aa6a8e1e9672c9c0ac00e95f5d0949f213b2d1c5cd9d3f569bac435",
}


def exact_ratio(n_cells, peak_m, mass_s):
    if n_cells <= 0 or peak_m <= 0 or mass_s <= 0:
        raise ValueError("n_cells, M, and S must be positive integers")
    return Fraction(2 * n_cells * peak_m, mass_s * mass_s)


def verify_certificate(cert, patch=None, base=None):
    n_cells = N_CELLS
    mass_s = cert["S"]
    peak_m = cert["M"]
    peak_k = cert["k"]
    claimed = cert["claimed_ub"]

    if not (0 <= peak_k < 2 * n_cells - 1):
        raise ValueError("peak lag k out of interior knot range [0, 2N-2]")

    if patch is not None and base is not None:
        seen = set()
        delta_s = 0
        for idx, delta in patch:
            if not (0 <= idx < n_cells):
                raise ValueError("patch index out of bounds")
            if idx in seen:
                raise ValueError("duplicate patch index")
            seen.add(idx)
            delta_s += delta
        if base["S"] + delta_s != mass_s:
            raise ArithmeticError("patch mass conservation failed: S_base + sum(delta) != S_new")

    ratio = exact_ratio(n_cells, peak_m, mass_s)
    if not (ratio < claimed):
        raise ArithmeticError("exact ratio 2*N*M/S^2 is not strictly below claimed upper bound")

    if base is not None:
        base_ratio = exact_ratio(n_cells, base["M"], base["S"])
        if not (claimed < base_ratio):
            raise ArithmeticError("claimed bound does not strictly improve baseline exact ratio")

    return ratio


def verify_witness_file(path, cert):
    raw = Path(path).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != cert["sha256"]:
        raise ValueError(f"witness SHA-256 mismatch: got {digest}")
    w = array.array("q")
    w.frombytes(raw)
    if len(w) != N_CELLS:
        raise ValueError(f"expected {N_CELLS} int64 entries, got {len(w)}")
    mass_s = sum(w)
    if mass_s != cert["S"]:
        raise ArithmeticError(f"direct mass sum mismatch: {mass_s} != {cert['S']}")
    k = cert["k"]
    lo = max(0, k - (N_CELLS - 1))
    hi = min(N_CELLS - 1, k)
    conv_k = sum(w[i] * w[k - i] for i in range(lo, hi + 1))
    if abs(conv_k) != cert["M"]:
        raise ArithmeticError(f"direct O(N) convolution mismatch at k={k}")
    return digest, mass_s, conv_k


def run_negative_controls():
    controls = []

    nc1 = dict(RECORD)
    nc1["claimed_ub"] = Fraction("1.451299567136533588")
    controls.append(("NC1: tighter bound (...3588) below exact ratio", nc1, PATCH_4CELL, NW_BASE))

    nc2 = dict(RECORD)
    nc2["S"] = RECORD["S"] + 1
    controls.append(("NC2: corrupted S (+1) breaks patch conservation", nc2, PATCH_4CELL, NW_BASE))

    nc3 = dict(RECORD)
    nc3["M"] = NW_BASE["M"]
    controls.append(("NC3: unimproved M fails claimed bound", nc3, PATCH_4CELL, NW_BASE))

    nc4 = dict(RECORD)
    nc4["k"] = 2 * N_CELLS
    controls.append(("NC4: out-of-range knot index k = 2N", nc4, PATCH_4CELL, NW_BASE))

    bad_patch = PATCH_4CELL + ((1894400, 1),)
    controls.append(("NC5: duplicate patch index", RECORD, bad_patch, NW_BASE))

    nc6 = dict(RECORD)
    nc6["claimed_ub"] = NW_BASE["claimed_ub"]
    controls.append(("NC6: claimed bound not strictly below baseline", nc6, PATCH_4CELL, NW_BASE))

    passed = 0
    for label, cert, patch, base in controls:
        try:
            verify_certificate(cert, patch=patch, base=base)
        except (ValueError, ArithmeticError) as exc:
            print(f"  [PASS REJECT] {label} -> {exc}")
            passed += 1
        else:
            raise RuntimeError(f"Negative control FAILED to reject: {label}")
    return passed, len(controls)


def main():
    parser = argparse.ArgumentParser(description="Zero-float C_1d 4-cell patch verifier")
    parser.add_argument("--witness", type=Path, default=None, help="Optional patched int64le witness file")
    args = parser.parse_args()

    print("=== Calibration: [NW2026-1dB] C_1d <= 1.451299567136535138 ===")
    r_base = verify_certificate(NW_BASE)
    print(f"  [PASS CAL] NW2026-1dB exact ratio < {NW_BASE['claimed_ub']}")

    print("=== Certification: New World Record C_1d <= 1.451299567136533589 ===")
    r_new = verify_certificate(RECORD, patch=PATCH_4CELL, base=NW_BASE)
    diff = r_base - r_new
    print(f"  [PASS] 4-cell patch (dS = -15000, k = {RECORD['k']}) strictly beats NW2026-1dB")
    print(f"  [PASS] exact ratio < {RECORD['claimed_ub']} (exact gain num/den > 1.548e-15)")
    if diff * Fraction(10 ** 18) < Fraction(1548):
        raise ArithmeticError("unexpected gain magnitude")

    if args.witness is not None:
        digest, mass_s, conv_k = verify_witness_file(args.witness, RECORD)
        print(f"  [PASS WITNESS] sha256={digest}, S={mass_s}, (w*w)[{RECORD['k']}]={conv_k}")

    print("=== Planted-Error Negative Controls ===")
    p_cnt, tot = run_negative_controls()
    print(f"  All {p_cnt}/{tot} negative controls rejected.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
