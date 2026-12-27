# Tight Zero-Float Rational Bounds and Emergent Bell Commutation for the Unrestricted Two-Copy Quantum Cloning Game

**Author:** Chucheng Xiang (`xcc2020@mail.ustc.edu.cn`, ORCID: [`0009-0000-3310-5528`](https://orcid.org/0009-0000-3310-5528))  
**Preprint:** [`paper/paper.pdf`](paper/paper.pdf) ([LaTeX source](paper/paper.tex)) · [`aiXiv:2612.03141`](https://aixiv.online/abs/2612.03141)  
**Zenodo DOI:** [`10.5281/zenodo.25004547`](https://doi.org/10.5281/zenodo.25004547) (Concept DOI: [`10.5281/zenodo.25004546`](https://doi.org/10.5281/zenodo.25004546), [Record `25004547`](https://zenodo.org/records/25004547))  
**Repository:** `https://github.com/xccElephant/two-copy-cloning-game-bounds`

---

## Scope and Main Result

For the unrestricted two-player, two-copy quantum cloning game $\mathrm{QCG}_2^{\times 2}$ (Naig & Fenner, [`arXiv:2608.00930`](https://arxiv.org/abs/2608.00930); [QIQCOP Zoo `op_f92f25883c32f923`](https://qiqc-op.com/problem/op_f92f25883c32f923/)), the prior open interval was

$$\frac{5+\sqrt{17}}{16} \approx 0.5701941016 \;\le\; \omega^*\!\left(\mathrm{QCG}_2^{\times 2}\right) \;\le\; \frac{11+\sqrt{65}}{32} \approx 0.5956955546 \qquad (\text{gap } 0.02550145).$$

**Explicit honest scope:** The exact unrestricted value $\omega^*(\mathrm{QCG}_2^{\times 2})$ remains **open** within a residual gap of $0.000808$. We strictly shatter **both** endpoints with **100% zero-float, zero-dependency exact algebraic and rational certificates**, narrowing the open interval by **$31.6\times$** (eliminating **$96.83\%$** of the open gap):

$$\frac{z^*}{16} = 0.5748151562056305\ldots \;\le\; \omega^*\!\left(\mathrm{QCG}_2^{\times 2}\right) \;\le\; \frac{719528587}{1250000000} = 0.5756228696 \qquad (\text{gap } 0.00080771),$$

where $z^* = 9.1970424992900875\ldots$ is the largest real root of the irreducible monic cubic $z^3 - 14 z^2 + 47 z - 26 = 0$. (Our unshifted `T3_P01_SameCoord` SDP attains `0.575557729646`, numerical gap `0.00074257`, `34.3x` narrower.)

### Four Core Contributions

1. **Exact $d=2$ Lower Bound & Numerical Ancilla-Dimension Study:**
   - With one ancilla qubit per player ($d_A=d_B=2$), an explicit half-integer real orthogonal gate $U_{\text{exact}}$ ($2 U_{\text{exact}} \in \mathbb{Z}^{8\times 8}$) certifies $\omega^*(\mathrm{QCG}_2^{\times 2}) \ge \omega_{d=2}(\mathrm{QCG}_2^{\times 2}) \ge z^*/16$ via a $256$-dimensional eigenstate $|\psi\rangle \in \mathbb{Q}(z^*)^{256}$ having $106$ nonzero entries and only $16$ distinct small-integer quadratic amplitudes.
   - As numerical evidence (without fixed-dimension global upper-bound proofs), multi-start Riemannian and CPTP Choi see-saw optimizations plateau near $0.57153875$ at $d_A=d_B=1$ and plateau at $z^*/16$ to $<10^{-15}$ across $(d_A, d_B) \in \{(2,2),(3,3),(4,4),(4,2),(5,5),(6,6)\}$ (up to $\dim \mathcal{H} = 2{,}304$); proving $\omega_{d=1} < z^*/16$ or $\omega_{d=2} = z^*/16$ remains open.
2. **Zero-Float Unconditional NC-SOS Upper Bounds (`T2` and `T3_P01_SameCoord`):**
   - Formulated over the zero-loss $10$-qubit Matrix-Pauli Choi $*$-algebra $\mathcal{U}$ with order-$4{,}608$ semidirect-product symmetry $(O_1 \times O_2) \rtimes (V_4 \times \{\mathrm{id}, \tau_{\text{conj}}\})$ and effective quotient $D_4 \times \mathbb{Z}_2$ / $\mathbb{Z}_2^3$ $28$-block Wedderburn reduction.
   - `cert_nc_sos_T2.json.gz` (`1.4 MB`): exact Gershgorin–Cholesky strict PD + exact sequential Reynolds averaging certifying $\omega^* \le \frac{14402843421928886609}{25000000000000000000} \approx 0.5761137369$ with **0 residual words**.
   - `cert_nc_sos_T3_P01_SameCoord.json.gz` (`3.9 MB`): exact Gershgorin–Cholesky strict PD + exact Hermitian unitary-word SOS remainder certifying $\omega^* \le \frac{719528587}{1250000000} = 0.5756228696$ unconditionally over all finite- and infinite-dimensional commuting-operator strategies.
   - `scripts/verify_nc_sos.py` unconditionally validates all subgroup, character-table, and orbit-representative identities (with zero `assert`-only guards), verified under both `python3 -I` and `python3 -O` by `scripts/test_verifier_soundness.py`.
3. **Floating-Point Operator Consistency & Complementary-Slackness Diagnostics (`< 1e-15`):**
   - Separate from the zero-float rational proofs above, `scripts/audit_complementary_slackness.py` runs IEEE-754 double-precision NumPy diagnostics confirming operator agreement between the $10$-qubit Pauli game operator $\mathcal{G}$ and Naig–Fenner's textbook Bell-projector definition Eq. (3) across random complex unitaries (`< 1e-15`, tolerance `1e-13`), and evaluating our $d=2$ strategy across all 28 blocks of `T2`, observing numerical PSD feasibility within tolerance ($\min \lambda_{\min} > -10^{-12}$; diagnostic check, not an exact PSD proof) and $\sum_{b=1}^{28} \operatorname{Tr}(Z_b M_b^*) \approx \lambda_{\text{cert}}^{(T2)} - z^*/16 = 0.001298580671525$ within `< 1e-15` (tolerance `1e-12`).
4. **Emergent Bell Commutation & Wild-Algebra Diagnosis:**
   - Proves analytically (and checks in exact rational arithmetic) that $U_{\text{exact}}$ satisfies $[E_1, E'_1] = [E_2, E'_2] = [F_1, F'_1] = [F_2, F'_2] = 0$, generalizing both Naig–Fenner's challenge-independent class ($9/16$) and their conditioned-Pauli counterexample ($(5+\sqrt{17})/16$). Imposing this single relation numerically collapses `Matrix-Pauli T1` to $0.5748164$ ($+1.24\times 10^{-6}$ above $z^*/16$), while numerical span analysis finds $\dim_{\mathbb{C}} \langle a_1, a_2, a'_1, a'_2 \rangle = 64/64$ in $M_8(\mathbb{C})$, highlighting the wild non-Type-I structure of $M_4(\mathbb{C}) * M_2(\mathbb{C}) * M_2(\mathbb{C})$ governing the residual $0.00074$ gap.

---

## Zero-Dependency Verification (Python 3 Standard Library Only)

All mathematical bounds require **only Python 3** (zero third-party packages, zero floating-point trust, and zero `assert`-only guards):

```bash
# 1. Verify archive integrity
shasum -a 256 -c SHA256SUMS.txt

# 2. Run negative & positive NC-SOS verifier soundness regression tests under -I and -O (~25s)
python3 scripts/test_verifier_soundness.py

# 3. Verify exact d=2 lower bound omega* >= z*/16 (~0.6s using cert, or ~20s from scratch)
python3 -I scripts/verify_lower_bound.py
python3 -I scripts/verify_lower_bound.py --solve-from-scratch
python3 -O scripts/verify_lower_bound.py

# 4. Verify exact rational T2 NC-SOS upper bound <= 0.5761137369 (~132s; --psd-only ~1.5s)
python3 -I scripts/verify_nc_sos.py certificates/cert_nc_sos_T2.json.gz

# 5. Verify tightest exact rational T3_P01_SameCoord NC-SOS upper bound <= 719528587/1250000000 (~681s; --psd-only ~9s)
python3 -I scripts/verify_nc_sos.py certificates/cert_nc_sos_T3_P01_SameCoord.json.gz
```

Optional IEEE-754 floating-point numerical consistency diagnostic (requires only `numpy`, ~44s; separate from the zero-float proofs above):

```bash
python3 -I scripts/audit_complementary_slackness.py
```

---

## Summary of Certified Bounds

| Result | Exact Formula | Decimal Value | Gap to $z^*/16$ | Verifier & Runtime |
| --- | --- | --- | --- | --- |
| Naig–Fenner LB (prior) | $(5+\sqrt{17})/16$ | `0.5701941016` | `-0.00462105` | Baseline |
| **New Certified LB ($d=2$)** | **$z^*/16$ ($z^3 - 14z^2 + 47z - 26 = 0$)** | **`0.5748151562`** | **`0`** | `verify_lower_bound.py` (`0.6s` / `20.4s`) |
| **New Certified UB (`T3_P01_SameCoord`)** | **$719528587 / 1250000000$** | **`0.5756228696`** | **`+0.00080771`** | `verify_nc_sos.py` (`681s`, stdlib) |
| New Certified UB (`T2`, 0 residual) | $14402843421928886609 / 25000000000000000000$ | `0.5761137369` | `+0.00129858` | `verify_nc_sos.py` (`112s`, stdlib) |
| Naig–Fenner UB (prior) | $(11+\sqrt{65})/32$ | `0.5956955546` | `+0.02088040` | Baseline |

---

## Archive Contents and SHA-256 Checksums

| File | Description | Size | SHA-256 |
| --- | --- | --- | --- |
| `certificates/cert_lower_bound_d2.json` | Exact $2 U_{\text{exact}}$, cubic $p(z)$, 106-entry $\mathbb{Z}[z^*]$ eigenvector | `7.0 KB` | `d2de20dcd0b1620223e668559c5b67c49378569bf24745405271f7aaf85d63b9` |
| `certificates/cert_nc_sos_T2.json.gz` | 28-block exact rational NC-SOS cert (`<= 0.5761137369`, 0 residual) | `1.4 MB` | `f8c6c7fddcbc5704573b1d0413c6ffb15ed43d85ac2cb4fc5e14b538442d7d1a` |
| `certificates/cert_nc_sos_T3_P01_SameCoord.json.gz` | 28-block exact rational NC-SOS cert (`<= 719528587/1250000000`) | `3.9 MB` | `8464833e7878c23de7745171af634f84205834857f374f1d112d0146e002e036` |
| `scripts/verify_lower_bound.py` | Pure-stdlib zero-float lower-bound & Bell-commutation verifier (no `assert` guards) | `20 KB` | `f8ced700f251ca24e658acabcf48372963ee83ba7ab43fe18fda1a5baea19a85` |
| `scripts/verify_nc_sos.py` | Pure-stdlib zero-float NC-SOS verifier with unconditional group/character/orbit checks | `32 KB` | `b0b6a60026d6acadf456757df7beff07e082807f974bc4b00a0746081363c1cb` |
| `scripts/test_verifier_soundness.py` | Pure-stdlib soundness regression suite (`python3 -I` and `python3 -O`) | `7.8 KB` | `cae9362b6ab8d775df6120db7139004e45e2692bc0957f431c013e917d29a209` |
| `scripts/audit_complementary_slackness.py` | IEEE-754 floating-point NumPy operator & 28-block complementary-slackness diagnostic | `20 KB` | `7b88fdb2ed2a5056446179e1da689352e64a79a3300a62ed35209c0dc9d1c78a` |
| `paper/paper.tex` | Self-contained LaTeX preprint source (v2) | `62 KB` | `d56092fe79a648e68659f285f25fdc5208a7f2517c633761e4c1123dd25dcdfe` |
| `paper/paper.pdf` | Compiled preprint PDF (v2) | `497 KB` | `34d607dbf37394953c939fc46ec9c429bf81cb09ae5879c0638113f688b839e6` |

---

## Verification Independence

All mathematical bounds rest exclusively on complete analytic proofs and deterministic, zero-dependency, zero-float pure-Python exact algebraic and rational verifiers checked continuously via GitHub Actions.

## Citation

See [`CITATION.cff`](CITATION.cff) or cite:

```bibtex
@misc{xiang2026twocopycloning,
  author       = {Xiang, Chucheng},
  title        = {Tight Zero-Float Rational Bounds and Emergent Bell Commutation for the Unrestricted Two-Copy Quantum Cloning Game},
  year         = {2026},
  month        = dec,
  howpublished = {\url{https://github.com/xccElephant/two-copy-cloning-game-bounds}},
  doi          = {10.5281/zenodo.25004547},
  note         = {Preprint and zero-float rational verification bundle, v2.0.0; aiXiv:2612.03141}
}
```

## License

Released under the [MIT License](LICENSE).
