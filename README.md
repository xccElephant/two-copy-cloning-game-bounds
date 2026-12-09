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

1. **Exact $d=2$ Lower Bound & Strict Ancilla-Entanglement Separation:**
   - Even without ancillas ($d_A=d_B=1$), $\omega_{d=1} \approx 0.57153875 > (5+\sqrt{17})/16$.
   - With one ancilla qubit per player ($d_A=d_B=2$), an explicit half-integer real orthogonal gate $U_{\text{exact}}$ ($2 U_{\text{exact}} \in \mathbb{Z}^{8\times 8}$) achieves $\omega_{d=2} \ge z^*/16$ via a $256$-dimensional eigenstate $|\psi\rangle \in \mathbb{Q}(z^*)^{256}$ having $106$ nonzero entries and only $16$ distinct small-integer quadratic amplitudes. Unconstrained optimization across $(d_A, d_B) \in \{(2,2),(3,3),(4,4),(4,2),(5,5),(6,6)\}$ (up to $\dim \mathcal{H} = 2{,}304$) hard-plateaus at $z^*/16$ to $<10^{-15}$.
2. **Zero-Float Unconditional NC-SOS Upper Bounds (`T2` and `T3_P01_SameCoord`):**
   - Formulated over the zero-loss $10$-qubit Matrix-Pauli Choi $*$-algebra $\mathcal{U}$ with order-$4{,}608$ symmetry $O_1 \times O_2 \times V_4 \times \{\mathrm{id}, \tau_{\text{conj}}\}$ and $28$-block $D_4 \times \mathbb{Z}_2$ Wedderburn reduction.
   - `cert_nc_sos_T2.json.gz` (`1.4 MB`): exact Gershgorin–Cholesky strict PD + exact sequential Reynolds averaging certifying $\omega^* \le \frac{14402843421928886609}{25000000000000000000} \approx 0.5761137369$ with **0 residual words**.
   - `cert_nc_sos_T3_P01_SameCoord.json.gz` (`3.9 MB`): exact Gershgorin–Cholesky strict PD + exact Hermitian unitary-word SOS remainder certifying $\omega^* \le \frac{719528587}{1250000000} = 0.5756228696$ unconditionally over all finite- and infinite-dimensional commuting-operator strategies.
3. **Adversarial Cross-Check & Complementary-Slackness Audit (`< 5e-16`):**
   - Independently verifies exact operator equality between the $10$-qubit Pauli game operator $\mathcal{G}$ and Naig–Fenner's textbook Bell-projector definition Eq. (3) across random complex unitaries (`< 1e-15`), and evaluates our $d=2$ strategy across all 28 blocks of `T2`, confirming PSD feasibility ($\min \lambda_{\min} > -10^{-13}$) and $\sum_{b=1}^{28} \operatorname{Tr}(Z_b M_b^*) = \lambda_{\text{cert}}^{(T2)} - z^*/16 = 0.001298580671525$ to machine epsilon (`1.7e-16`--`4.7e-16`).
4. **Emergent Bell Commutation & Wild-Algebra Diagnosis:**
   - Proves analytically (and checks in exact rational arithmetic) that $U_{\text{exact}}$ satisfies $[E_1, E'_1] = [E_2, E'_2] = [F_1, F'_1] = [F_2, F'_2] = 0$, generalizing both Naig–Fenner's challenge-independent class ($9/16$) and their conditioned-Pauli counterexample ($(5+\sqrt{17})/16$). Imposing this single relation collapses `Matrix-Pauli T1` to $0.5748164$ ($+1.24\times 10^{-6}$ above $z^*/16$), while Alice's generated algebra $\langle a_1, a_2, a'_1, a'_2 \rangle = M_8(\mathbb{C})$ ($\dim = 64/64$) highlights the wild non-Type-I structure of $M_4(\mathbb{C}) * M_2(\mathbb{C}) * M_2(\mathbb{C})$ governing the residual $0.00074$ gap.

---

## Zero-Dependency Verification (Python 3 Standard Library Only)

All mathematical bounds require **only Python 3** (zero third-party packages, zero floating-point trust):

```bash
# 1. Verify archive integrity
shasum -a 256 -c SHA256SUMS.txt

# 2. Verify exact d=2 lower bound omega* >= z*/16 (~0.6s using cert, or ~20s from scratch)
python3 scripts/verify_lower_bound.py
python3 scripts/verify_lower_bound.py --solve-from-scratch

# 3. Verify exact rational T2 NC-SOS upper bound <= 0.5761137369 (~112s; --psd-only ~1s)
python3 scripts/verify_nc_sos.py certificates/cert_nc_sos_T2.json.gz

# 4. Verify tightest exact rational T3_P01_SameCoord NC-SOS upper bound <= 719528587/1250000000 (~681s; --psd-only ~7s)
python3 scripts/verify_nc_sos.py certificates/cert_nc_sos_T3_P01_SameCoord.json.gz
```

Optional complementary-slackness and operator-equivalence audit (requires only `numpy`, ~36s):

```bash
python3 scripts/audit_complementary_slackness.py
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
| `scripts/verify_lower_bound.py` | Pure-stdlib zero-float lower-bound & Bell-commutation verifier | `12 KB` | `6ce59a1b0b5451d708004bfb65a1bd074b1cbebbce97a16965c2fca42064be5a` |
| `scripts/verify_nc_sos.py` | Pure-stdlib zero-float NC-SOS upper-bound verifier | `15 KB` | `fa75bc54503ba73dbce8fbc771ae13c35b0921842358bde827ac822047719727` |
| `scripts/audit_complementary_slackness.py` | Self-contained operator & 28-block complementary-slackness audit | `14 KB` | `3574c93ff25da16fb94bffdc7d5061085af15326b10ace1000c3c8c3e2c26c6d` |
| `paper/paper.tex` | Self-contained LaTeX preprint source | `55 KB` | `037544fe844bac477fcb3e7eccc19285eddd9e132264e3f63cf5353f2effdd50` |
| `paper/paper.pdf` | Compiled 13-page preprint PDF | `472 KB` | `0c3e70287ff466573a941a0da4159eefcc024c44a3aa69322e456b7e14961292` |

---

## Provenance and AI-Assistance Disclosure

AI-assisted coding and mathematical reasoning tools assisted with numerical optimization, SDP symmetry engineering, rational certificate extraction, and manuscript preparation under the direction and review of Chucheng Xiang. No mathematical claim rests on any AI system: every lower and upper bound is certified by deterministic, zero-dependency, zero-float pure-Python exact algebraic and rational verifiers checked continuously via GitHub Actions, and the emergent Bell-commutation result carries a self-contained analytic proof.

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
  note         = {Preprint and zero-float rational verification bundle, v1.0.0; aiXiv:2612.03141}
}
```

## License

Released under the [MIT License](LICENSE).
