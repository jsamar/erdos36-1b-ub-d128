# Erdős Problem #36 (`C_1b`) — Float64-Proof `D = 2^128`, 80-Decimal-Place Certified Upper Bound (`[Sam2026p]`)

This repository contains the exact `D = 2^128` step-function witness, metadata, and standalone zero-float pure-Python standard-library verifier certifying the upper bound for the Erdős Minimum Overlap Constant $C_{1b}$:

$$
C_{1b} \le \frac{603993287593708081870745177601714292891503104873356104470565744548280934016891923}{1585888454194282612521228210678989585958385709980613165084411070572378223548563456}
$$

- **18-decimal ceiling:** `0.380854836288324860`
- **80-decimal ceiling:** `0.38085483628832485924971918232727319672860465113477523378275572218308648349940583`
- **80-decimal floor:** `0.38085483628832485924971918232727319672860465113477523378275572218308648349940582`
- **Independent `flint.arb` (`dps = 110`) enclosure radius:** `4.158e-112`
- **Grid:** $N = 219{,}136 = 4 \times 54{,}784$ equal cells on $[-1, 1]$, common denominator $D = 2^{128}$, exact unit mass $2 \sum_{i=0}^{N-1} H_i = N D$, $0 \le H_i \le D$.
- **Unique peak:** Convolution index $k = 288{,}587$ (shift $s = (N - 1) - k = -69{,}452$), exact integer peak:
  `M = 4831946300749664654965961420813714343132024838986848835764525956386247472135135384`.
- **Float64-Proof Property:** `215,968 / 219,136` (`98.55%`) of the heights contain non-zero sub-`float64` bits (bits 54–128). Reloading the witness through IEEE-754 `float64` ($D = 2^{53}$) strictly degrades the exact integer overlap peak by `+93539119375509424972420886188255751768472723378721055163948904` (`+7.372769e-21`).

## Independent Zero-Float Verification

Requires only Python 3.8+ standard library (zero external packages, zero floating-point arithmetic, zero `float()` calls):

```bash
python3 -B -O -I verify_d128_stdlib.py cert_meta_n219136_d128.json
```

The verifier independently performs:
1. SHA-256 verification of both the compressed `.17ble.xz` witness and decompressed raw 17-byte little-endian integer array.
2. Exact bounds (`0 <= H[i] <= 2^128`) and exact unit-mass conservation (`2 * sum(H) == N * D`).
3. Full exact integer overlap over all $2N - 1 = 438{,}271$ shifts via carry-free `decimal.Decimal` Kronecker integer multiplication (`traps[Inexact] = traps[Rounded] = True`), checked against the total-sum checksum and an independent $O(N)$ direct dot-product re-sum at the peak.
4. Exact rational reduction (`fractions.Fraction`) and exact 18-decimal and 80-decimal bracket checks.
5. Exact integer simulation of IEEE-754 `float64` rounding, confirming the bound strictly worsens upon `float64` reload.
6. `8/8` planted-error negative controls (including 1-ULP bit-128 mass tamper, 1-ULP peak tamper, wrong shift, out-of-range height, 80-decimal ceiling tamper, fraction tamper, and SHA-256 tamper).

## Files

| File | Description | SHA-256 |
| --- | --- | --- |
| `witness_c1b_n219136_d128.17ble.xz` | Compressed `N = 219,136`, `D = 2^128` heights (17-byte unsigned LE per cell, 1.2 MB) | `753d7c6fb6cac5298ee8b2de5706de748da1c5fad63faacbb7817b4c00975632` |
| `cert_meta_n219136_d128.json` | Exact fraction, 80-decimal bracket, and SHA-256 metadata | `b6a3e2f91113ce69026d093ac8574346608b08a9f1bb9830e96b0bd622c1b1cd` |
| `verify_d128_stdlib.py` | Standalone zero-float pure-Python stdlib verifier + `8/8` negative controls (`10.55 s`) | `d103a1d490109bc79aa91a1fb6fce710ea07304f0ac78b6e3781453db7c886c4` |
| `SEED_LICENSE_1b.txt` | Upstream MIT license attribution | `e4f703b3f39bec313d8f2017f95c88565cb47577a1dd82f2047fbff86cf360b3` |

## Lineage & Attribution

Built by refining the $N = 54{,}784$ MIT-licensed witness of `[Sun2026-1b]` (which refined `[Qua2026]` and `[Cor2026]`) to $N = 219{,}136$, followed by exact $D = 2^{128}$ polishing using `python-flint` (`fmpz_poly` exact integer convolution and `arb` ball arithmetic at `dps = 100`). Retains full upstream MIT attribution in `SEED_LICENSE_1b.txt`.

## AI Assistance Disclosure

Prepared with AI assistance (Google Antigravity / Gemini) under the direction and review of J. P. Samar (`@jsamar`), who directed the HPC optimization runs, reviewed the independent zero-float verification outputs, and reviewed the repository diff. Marked `*` pending independent third-party replay.
