# Certificate archive — "Explicit Separators for Consecutive Levels of Parrilo's Sum-of-Squares Hierarchy over the Copositive Cone"

Authors: Jiachen Shen (University of Houston) and Hui Zhong (Miami University).

This archive contains the exact rational certificates behind every theorem of the paper and a standalone
verifier that re-checks them from scratch in integer/rational arithmetic. It is self-contained: the verifier
imports nothing from the search code, runs no semidefinite solver, needs no network, and depends only on the
Python standard library.

## Verify (one command)

```
python verify.py
```

Expected output ends with a `PASS` line for each theorem:

```
STANDALONE VERIFICATION: PASS -- K_5^(1) subsetneq K_5^(2)
[A'] PASS -- D(1/16,64)HD + (1/800)J in K_5^(3) minus K_5^(2)
[T] PASS -- D(1/6,6)TD+(1/1000)J in K_5^(2) minus K_5^(1)
[L4] PASS -- D(1/12,48)HD + (1/1024)DJD in K_5^(4) minus K_5^(3)
ALL SEPARATIONS: PASS  (K1<K2, K2<K3, K3<K4, and the T(psi) orbit)
```
It fails (nonzero exit) if any bundle is missing or any check fails; every one of the four separations must
report PASS.

Requirements: Python >= 3.8, standard library only (`fractions`, `itertools`, `json`, `math`). Runtime: a few
seconds.

## What the verifier checks

For each certificate it (1) reconstructs the Horn matrix and the scaled/shifted matrix M from the stored
scaling D and shift, cross-checked against the archived copy; (2) expands `(sum x_i^2)^r p_M` as an exact
coefficient list; (3) confirms the block-Gram identity `z^T Q z = (sum x_i^2)^r p_M` monomial by monomial;
(4) evaluates the dual pairing exactly; (5) tests positive semidefiniteness of every Gram block and of the
full moment matrix by exact symmetric Gaussian elimination over the rationals. Altering any single certificate
entry by 1e-6 makes (3) or (5) fail. The quantum corollary's state matrix X is reconstructed from the level-1
dual functional and checked to be entrywise nonnegative, positive semidefinite, and to pair negatively with
the copositive matrix M*.

## Contents and SHA-256

| file | bytes | SHA-256 |
|------|------:|---------|
| `verify.py`                       | 15076  | `c99d4c1236d7e05cf35a656f1aac08c14e6a5a7317eb12607cc25e9abc479daf` |
| `figs/k5_certificate_bundle.json` | 34594  | `dc42275d8053587fecc849d3490efe0a0f4754ea2d4d799e4476dab21532f265` |
| `figs/k5_level3_bundle.json`      | 46722  | `b1b6892fa3fe2ecc1edb79880958743e72c24c175acfef920de91e2de14f4a0e` |
| `figs/k5_Torbit_bundle.json`      | 20449  | `3bcaa72d0396e1795f0f8b2afe8e6ec254090378426c6e120a7624b83e942a4d` |
| `figs/k5_level4_membership.json`  | 126698 | `062af28843cedaffc2697b9ddae5057f23d180d63b66108781a3f050ad49cd57` |
| `figs/k5_level4_dual.json`        | 8119   | `69a9d5fc26c3da77b803d54e1adc3b12fd3881bdf2cd043b3042e07c51beeffb` |

To reproduce the digests: `python -c "import hashlib;print(hashlib.sha256(open('verify.py','rb').read()).hexdigest())"`
(Windows PowerShell: `Get-FileHash verify.py -Algorithm SHA256`).

## Schema (JSON bundles)

All matrices and functionals are stored as exact rationals — integers, or strings `"p/q"` parsed by
`fractions.Fraction`. Monomials are exponent tuples over five variables. Gram blocks are `{z_indices, Q}`
(basis-index list and the rational block matrix). Dual functionals are maps from a comma-joined even-monomial
exponent tuple to a rational value.

- **`k5_certificate_bundle.json`** — Theorems 3.1 (`K_5^(1) ⊊ K_5^(2)`) and 7.1 (family). `D` scaling; `M0`
  = D·Horn·D; `eps_point`, `eps_lo` shifts; `gram_point`, `gram_lo` level-2 block Grams; `dual_y` level-1
  exclusion functional; `z3`, `z4` monomial bases.
- **`k5_level3_bundle.json`** — Theorem 4.1 (`K_5^(2) ⊊ K_5^(3)`). `M0`, `eps`, `gram_level3`,
  `dual_y_level2`, `pairing`, `z4`, `z5`.
- **`k5_Torbit_bundle.json`** — the `T(psi)` orbit theorem (`K_5^(1) ⊊ K_5^(2)`). `T`, `M0` = D·T·D, `eps`,
  `gram_level2`, `dual_y_level1`, `pairing`, `z3`, `z4`.
- **`k5_level4_membership.json`** — membership half of Theorem 5.1 (`M'' ∈ K_5^(4)`). `M` = M'',
  `gram_level4` (16 blocks, sizes 35/15/5), `eps`, `eps0`, `tau`, `den`, `z6`.
- **`k5_level4_dual.json`** — exclusion half of Theorem 5.1 (`M'' ∉ K_5^(3)`). `M`, `M0`, `DJD`, `eps`,
  `lambda` (degree-5 moment functional), `pairing_c3M` (exact rational, < 0), `rho`, `tau`, `theta`, `den`.

## License

The certificate data (`figs/*.json`) is released under CC-BY-4.0; the verifier (`verify.py`) under the MIT
License. See `LICENSE`.
