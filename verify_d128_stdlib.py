#!/usr/bin/env python3
"""
Standalone Zero-Float Pure-Python Standard-Library Verifier for D = 2^128 Witness.
Zero flint, zero numpy, zero float() calls, zero math imports!
Uses carry-free Decimal Kronecker integer product + direct O(N) peak dot-product
+ float64 reload corruption check + 8/8 planted-error negative controls.
"""
from decimal import Decimal, Inexact, Rounded, localcontext, MAX_PREC, MAX_EMAX
from fractions import Fraction
from hashlib import sha256
import json
import lzma
import sys
from pathlib import Path


def kronecker_peak(H, D):
    n = len(H)
    G_rev = [D - h for h in reversed(H)]
    limit = n * D * D
    width = len(str(limit))

    def pack(v):
        return Decimal("".join(str(x).zfill(width) for x in reversed(v)))

    with localcontext() as ctx:
        ctx.prec = MAX_PREC
        ctx.Emax = MAX_EMAX
        ctx.traps[Inexact] = ctx.traps[Rounded] = True
        raw = format(pack(H) * pack(G_rev), "f")

    count = 2 * n - 1
    if len(raw) > width * count:
        raise ValueError("Unexpected Kronecker product length")
    raw = raw.zfill(width * count)
    peak, at, total = -1, -1, 0
    for i in range(count):
        j = (count - 1 - i) * width
        v = int(raw[j : j + width])
        total += v
        if v > peak:
            peak, at = v, i

    if total != sum(H) * sum(G_rev):
        raise ValueError("Kronecker checksum mismatch")
    # Independent direct O(N) dot-product re-sum at peak
    direct = sum(H[j] * G_rev[at - j] for j in range(max(0, at - n + 1), min(n, at + 1)))
    if direct != peak:
        raise ValueError("Direct peak dot-product mismatch")
    return peak, at


def check_parsed(H, D, meta, peak_override=None):
    N = meta["N"]
    if len(H) != N:
        raise ValueError(f"Expected {N} heights, got {len(H)}")
    if min(H) < 0 or max(H) > D:
        raise ValueError("Height out of [0, D]")
    if 2 * sum(H) != N * D:
        raise ValueError("Mass defect: 2*sum(H) != N*D")

    peak, at = peak_override if peak_override is not None else kronecker_peak(H, D)
    if str(peak) != meta["exact_M"] or at != meta["peak_conv_idx"]:
        raise ArithmeticError(f"Peak mismatch: got M={peak} at {at}")

    exact = Fraction(2 * peak, N * D * D)
    if str(exact.numerator) != meta["exact_reduced_num"] or str(exact.denominator) != meta["exact_reduced_den"]:
        raise ArithmeticError("Reduced fraction mismatch")

    ceil80 = Fraction(meta["bound_80dec_ceil"])
    floor80 = Fraction(meta["bound_80dec_floor"])
    if not (floor80 <= exact <= ceil80):
        raise ArithmeticError("80-decimal bracket failed")
    if ceil80 - floor80 != Fraction(1, 10**80):
        raise ArithmeticError("80-decimal bracket width != 10^-80")
    ceil18 = Fraction(meta["bound_18dec_ceil"])
    if not (exact <= ceil18):
        raise ArithmeticError("18-decimal ceiling failed")
    return peak, at, exact


def check_float64_corruption(H, D, peak_128):
    """Exact integer simulation of rounding each H[i]/D to IEEE-754 float64 (D_53 = 2^53)."""
    shift = D.bit_length() - 1 - 53  # 128 - 53 = 75 bits
    half = 1 << (shift - 1)
    mask = (1 << shift) - 1
    sub_f64_cells = sum(1 for h in H if (h & mask) != 0)
    # Round-to-nearest-even to multiple of 2^75
    H53 = []
    for h in H:
        q, r = h >> shift, h & mask
        if r > half or (r == half and (q & 1)):
            q += 1
        H53.append(q << shift)
    # Rebalance unit mass by +/- 2^75 if rounding shifted sum(H53)
    target = (len(H) * D) // 2
    diff = (sum(H53) - target) >> shift
    if diff != 0:
        step = 1 << shift
        for idx in range(len(H53)):
            if diff > 0 and H53[idx] >= step:
                H53[idx] -= step
                diff -= 1
            elif diff < 0 and H53[idx] + step <= D:
                H53[idx] += step
                diff += 1
            if diff == 0:
                break
    peak_53, _ = kronecker_peak(H53, D)
    return sub_f64_cells, peak_53 - peak_128


def run_negative_controls(H, D, meta, xz_bytes, peak, at):
    """8 planted-error negative controls: every single one MUST fail."""
    cases = []

    # NC1: Corrupted xz SHA-256
    def nc1():
        bad = bytearray(xz_bytes)
        bad[-1] ^= 0x01
        if sha256(bytes(bad)).hexdigest() != meta["xz_sha256"]:
            raise ValueError("NC1 caught xz SHA-256 tamper")

    # NC2: Negative height
    def nc2():
        bad_H = list(H)
        bad_H[0] = -1
        check_parsed(bad_H, D, meta, peak_override=(peak, at))

    # NC3: Height > D (D + 1)
    def nc3():
        bad_H = list(H)
        bad_H[0] = D + 1
        check_parsed(bad_H, D, meta, peak_override=(peak, at))

    # NC4: 1-ULP bit-128 mass defect (+1 on a single cell)
    def nc4():
        bad_H = list(H)
        bad_H[100] += 1
        check_parsed(bad_H, D, meta, peak_override=(peak, at))

    # NC5: Wrong peak shift index
    def nc5():
        check_parsed(H, D, meta, peak_override=(peak, at + 1))

    # NC6: 1-ULP peak M tamper (M - 1)
    def nc6():
        check_parsed(H, D, meta, peak_override=(peak - 1, at))

    # NC7: 80-decimal ceiling tightened by 10^-80 (invalid upper bound)
    def nc7():
        bad_meta = dict(meta)
        bad_meta["bound_80dec_ceil"] = meta["bound_80dec_floor"]
        check_parsed(H, D, bad_meta, peak_override=(peak, at))

    # NC8: Reduced numerator tamper (+1)
    def nc8():
        bad_meta = dict(meta)
        bad_meta["exact_reduced_num"] = str(int(meta["exact_reduced_num"]) + 1)
        check_parsed(H, D, bad_meta, peak_override=(peak, at))

    cases = [
        ("NC1_xz_sha256_tamper", nc1),
        ("NC2_negative_height", nc2),
        ("NC3_height_gt_D", nc3),
        ("NC4_1ulp_bit128_mass_defect", nc4),
        ("NC5_wrong_peak_shift", nc5),
        ("NC6_1ulp_peak_M_tamper", nc6),
        ("NC7_80dec_ceil_tamper", nc7),
        ("NC8_reduced_fraction_tamper", nc8),
    ]
    passed = 0
    for name, fn in cases:
        try:
            fn()
        except (ValueError, ArithmeticError):
            passed += 1
            continue
        raise AssertionError(f"Negative control {name} unexpectedly succeeded!")
    print(f"[NEGATIVE CONTROLS PASS] {passed}/{len(cases)} planted-error checks rejected cleanly.")


def verify_witness(meta_path, run_nc=True, check_f64=True):
    meta = json.loads(meta_path.read_text())
    w_path = meta_path.parent / meta["filename"]
    xz_bytes = w_path.read_bytes()
    if sha256(xz_bytes).hexdigest() != meta["xz_sha256"]:
        raise ValueError("xz SHA-256 mismatch")
    raw = lzma.decompress(xz_bytes)
    if sha256(raw).hexdigest() != meta["raw_sha256"]:
        raise ValueError("raw SHA-256 mismatch")

    N = meta["N"]
    D = 1 << meta["D_bits"]
    bph = meta.get("bytes_per_height", 17)
    if len(raw) != N * bph:
        raise ValueError(f"Expected {N*bph} bytes, got {len(raw)}")
    H = [int.from_bytes(raw[i : i + bph], "little", signed=False) for i in range(0, len(raw), bph)]

    peak, at, exact = check_parsed(H, D, meta)
    print(f"[STDLIB ZERO-FLOAT VERIFIER PASS] N={N}, D=2^{meta['D_bits']}, k={at}, s={(N-1)-at}")
    print(f"  Exact 18-dec ceiling: {meta['bound_18dec_ceil']}")
    print(f"  Exact 80-dec ceiling: {meta['bound_80dec_ceil']}")
    print(f"  Exact 80-dec floor  : {meta['bound_80dec_floor']}")
    print(f"  Exact reduced frac  : {exact.numerator} / {exact.denominator}")

    if check_f64:
        sub_cells, delta_M = check_float64_corruption(H, D, peak)
        if delta_M <= 0:
            raise AssertionError(f"Expected float64 reload penalty > 0, got {delta_M}")
        print(
            f"[FLOAT64-PROOF VERIFIED] {sub_cells}/{N} cells use sub-float64 bits (bits 54..128); "
            f"IEEE-754 float64 reload worsens exact M by +{delta_M}"
        )

    if run_nc:
        run_negative_controls(H, D, meta, xz_bytes, peak, at)


if __name__ == "__main__":
    verify_witness(Path(sys.argv[1]))
