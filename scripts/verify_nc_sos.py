#!/usr/bin/env python3
"""
Standalone Zero-Float Exact Rational Verifier for Non-Commutative Sum-of-Squares (NC-SOS)
Upper Bounds on the Unrestricted Two-Player Two-Copy Quantum Cloning Game (QCG_2^{x2}).

Zero third-party dependencies: uses ONLY the Python 3 standard library
(`argparse`, `fractions`, `gzip`, `itertools`, `json`, `pathlib`, `sys`, `time`).

What this script verifies from first principles:
  1. Loads a certificate JSON or gzipped JSON (`.json` or `.json.gz`) specifying a
     claimed rational upper bound `lambda_cert` and 28 symmetric rational matrices `Z_b`
     (with basis orbit representatives `u_{b,i}` and characters `chi_b`).
  2. Verifies EVERY matrix `Z_b` is STRICTLY POSITIVE DEFINITE over Q using either:
       - exact rational Gershgorin-Cholesky (`Z_b = R_b^T R_b + E_b` with strict diagonal
         dominance `(E_b)_{ii} > sum_{j != i} |(E_b)_{ij}|`), or
       - exact rational LDL^T decomposition (`D_i > 0` for all pivots).
     This proves every block quadratic form is a strictly positive sum of squares in the
     10-qubit Pauli *-algebra U.
  3. Explicitly expands
       S = sum_b sum_{i,j} (Z_b)_{i,j} sum_{g in H_b} chi_b(g) b(u_{b,i})^dag g(b(u_{b,j}))
     in exact Gaussian rationals Q(i) modulo the exact 10-qubit Pauli *-algebra relations:
       - X_q^2 = Y_q^2 = Z_q^2 = I, X_q Y_q = i Z_q (cyclic) for each qubit q in 0..9,
       - [R1, *] = 0, [R2, *] = 0, [Alice, Bob] = 0, [a1, a2] = 0, [b1, b2] = 0.
  4. Applies exact sequential Reynolds averaging R_G over the symmetry group
     G = O_1 x O_2 x V_4 x {id, tau_conj} (order 4,608), where O_1 x O_2 x V_4 consists
     of *-automorphisms fixing the game operator G_op and tau_conj is the anti-linear
     *-automorphism (i -> -i, Y -> -Y, X -> X, Z -> Z) fixing G_op and preserving SOS.
  5. Constructs G_op = (1/4) sum_{x in {00,01,10,11}} Phi(R1, Q1) Phi(R2, Q2) directly
     from Phi(R, Q) = (1/4)(I + X_R X_Q - Y_R Y_Q + Z_R Z_Q), and verifies the exact
     polynomial identity in U:
       - Mode `exact_zero` (T2): R_G(S) == lambda_cert * I - G_op identically (0 residual words).
       - Mode `unitary_word_sos` (T3_P01_SameCoord): E := R_G(S) + G_op - lambda_0 * I is
         verified Hermitian (E_{w^dag} == conj(E_w)) on every word w != I, and absorbed via
         the exact unitary-word SOS identity (w^dag w = I) with R_l1 = sum_{w != I}(|re|+|im|),
         verifying lambda_0 + R_l1 <= lambda_cert identically.

A PASS proves unconditionally for ALL finite- and infinite-dimensional commuting-operator
quantum strategies that omega*(QCG_2^{x2}) <= lambda_cert.
"""

import argparse
import gzip
import json
import sys
import time
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path

# 10 qubits: R1=0, a1=1, a1'=2, b1=3, b1'=4, R2=5, a2=6, a2'=7, b2=8, b2'=9
R1, A1, A1P, B1, B1P, R2, A2, A2P, B2, B2P = range(10)
Q_COORD = (0, 0, 0, 0, 0, 1, 1, 1, 1, 1)

# Non-commuting qubit pairs (10 unordered pairs out of 45)
NON_COMM = {
    (A1, A1P), (A1, A2P), (A2, A1P), (A2, A2P), (A1P, A2P),
    (B1, B1P), (B1, B2P), (B2, B1P), (B2, B2P), (B1P, B2P),
}
NON_COMM = NON_COMM | {(y, x) for (x, y) in NON_COMM}


def comm(q1, q2):
    return q1 != q2 and (q1, q2) not in NON_COMM


# Exact Gaussian rational (re, im) arithmetic using Fraction
ZERO = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))
IMAG = (Fraction(0), Fraction(1))
NEG_IMAG = (Fraction(0), Fraction(-1))


def c_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def c_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def c_scale(a, f):
    return (a[0] * f, a[1] * f)


def c_conj(a):
    return (a[0], -a[1])


PMUL = {
    (1, 1): (ONE, 0),      (2, 2): (ONE, 0),      (3, 3): (ONE, 0),
    (1, 2): (IMAG, 3),     (2, 3): (IMAG, 1),     (3, 1): (IMAG, 2),
    (2, 1): (NEG_IMAG, 3), (3, 2): (NEG_IMAG, 1), (1, 3): (NEG_IMAG, 2),
}

# Confluent canonical sort key: Referee (0,1) < Alice (2..5) < Bob (6..9)
SORT_KEY = {
    R1: 0, R2: 1,
    A1: 2, A2: 3, A1P: 4, A2P: 5,
    B1: 6, B2: 7, B1P: 8, B2P: 9,
}


def reduce_word(word):
    """Exact confluent canonical reduction in the 10-qubit Pauli *-algebra."""
    ph = ONE
    arr = list(word)
    changed = True
    while changed:
        changed = False
        i = 0
        while i < len(arr) - 1:
            q1, p1 = arr[i]
            q2, p2 = arr[i + 1]
            if q1 == q2:
                m_ph, pnew = PMUL[(p1, p2)]
                ph = c_mul(ph, m_ph)
                if pnew == 0:
                    del arr[i:i + 2]
                else:
                    arr[i] = (q1, pnew)
                    del arr[i + 1]
                changed = True
                if i > 0:
                    i -= 1
                continue
            if SORT_KEY[q1] > SORT_KEY[q2] and comm(q1, q2):
                arr[i], arr[i + 1] = arr[i + 1], arr[i]
                changed = True
                if i > 0:
                    i -= 1
                continue
            i += 1
        n = len(arr)
        found = False
        for i in range(n):
            qi, pi = arr[i]
            for j in range(i + 1, n):
                if arr[j][0] == qi and all(comm(qi, arr[k][0]) for k in range(i + 1, j)):
                    m_ph, pnew = PMUL[(pi, arr[j][1])]
                    ph = c_mul(ph, m_ph)
                    del arr[j]
                    if pnew == 0:
                        del arr[i]
                    else:
                        arr[i] = (qi, pnew)
                    changed = True
                    found = True
                    break
            if found:
                break
    return ph, tuple(arr)


def exact_ldlt(Z):
    """Exact rational LDL^T check: returns (True, min(D)) iff Z is strictly positive definite."""
    n = len(Z)
    L = [[Fraction(0)] * n for _ in range(n)]
    D = [Fraction(0)] * n
    for j in range(n):
        s = Z[j][j]
        for k in range(j):
            if L[j][k]:
                s -= L[j][k] * L[j][k] * D[k]
        if s <= 0:
            return False, s
        D[j] = s
        L[j][j] = Fraction(1)
        inv_s = Fraction(1, 1) / s
        for i in range(j + 1, n):
            t = Z[i][j]
            for k in range(j):
                if L[i][k] and L[j][k]:
                    t -= L[i][k] * L[j][k] * D[k]
            L[i][j] = t * inv_s
    return True, min(D)


# 24 proper octahedral rotations O < SO(3)
OCT24 = []
for perm in permutations([1, 2, 3]):
    inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
    par = -1 if (inv % 2) else 1
    for s1, s2, s3 in product([1, -1], repeat=3):
        if par * s1 * s2 * s3 == 1:
            OCT24.append(((0,) + perm, (1, s1, s2, s3)))
assert len(OCT24) == 24

ETA = (1, 1, -1, 1)  # player qubit tilde_sigma = (X, -Y, Z)
O_X = ((0, 1, 3, 2), (1, 1, 1, -1))
Q_COPY = (5, 6, 7, 8, 9, 0, 1, 2, 3, 4)
Q_AB = (0, 3, 4, 1, 2, 5, 8, 9, 6, 7)
Q_ID = tuple(range(10))
Q_BOTH = tuple(Q_COPY[Q_AB[i]] for i in range(10))


def apply_oct_word(w, coord, oct_e):
    perm, signs = oct_e
    sgn = 1
    nw = []
    for q, p in w:
        if Q_COORD[q] == coord:
            if q in (R1, R2):
                sgn *= signs[p]
                nw.append((q, perm[p]))
            else:
                sgn *= ETA[p] * signs[p] * ETA[perm[p]]
                nw.append((q, perm[p]))
        else:
            nw.append((q, p))
    ph, rw = reduce_word(tuple(nw))
    return c_scale(ph, Fraction(sgn)), rw


def apply_perm_word(w, perm):
    return reduce_word(tuple((perm[q], p) for q, p in w))


def apply_subgroup_elem(w, group_name, g_idx):
    """Apply element g_idx of subgroup H_b (g8 or g16)."""
    do_copy = (g_idx >= 8)
    idx8 = g_idx % 8
    cur_ph = ONE
    cur_w = w
    if idx8 in (3, 5, 6, 7):
        ph, cur_w = apply_oct_word(cur_w, 1, O_X)
        cur_ph = c_mul(cur_ph, ph)
    if idx8 in (2, 4, 6, 7):
        ph, cur_w = apply_oct_word(cur_w, 0, O_X)
        cur_ph = c_mul(cur_ph, ph)
    if idx8 in (1, 4, 5, 7):
        ph, cur_w = apply_perm_word(cur_w, Q_AB)
        cur_ph = c_mul(cur_ph, ph)
    if do_copy:
        ph, cur_w = apply_perm_word(cur_w, Q_COPY)
        cur_ph = c_mul(cur_ph, ph)
    return cur_ph, cur_w


def real_phase_exact(w):
    nY = sum(1 for _, p in w if p == 2)
    return IMAG if (nY % 2 == 1) else ONE


def add_term(d, w, c):
    if c == ZERO:
        return
    prev = d.get(w, ZERO)
    nv = c_add(prev, c)
    if nv == ZERO:
        d.pop(w, None)
    else:
        d[w] = nv


def reynolds_average(expr):
    """Exact sequential Reynolds average over G = O_1 x O_2 x V_4 x {id, tau_conj}."""
    inv24 = Fraction(1, 24)
    d1 = {}
    for w, c in expr.items():
        c0 = 0
        for q, p in w:
            if Q_COORD[q] == 0:
                c0 ^= p
        if c0 != 0:
            continue
        for o in OCT24:
            ph, rw = apply_oct_word(w, 0, o)
            add_term(d1, rw, c_scale(c_mul(c, ph), inv24))

    d2 = {}
    for w, c in d1.items():
        c1 = 0
        for q, p in w:
            if Q_COORD[q] == 1:
                c1 ^= p
        if c1 != 0:
            continue
        for o in OCT24:
            ph, rw = apply_oct_word(w, 1, o)
            add_term(d2, rw, c_scale(c_mul(c, ph), inv24))

    inv4 = Fraction(1, 4)
    d3 = {}
    for w, c in d2.items():
        for perm in (Q_ID, Q_COPY, Q_AB, Q_BOTH):
            ph, rw = apply_perm_word(w, perm)
            add_term(d3, rw, c_scale(c_mul(c, ph), inv4))

    inv2 = Fraction(1, 2)
    d4 = {}
    for w, c in d3.items():
        add_term(d4, w, c_scale(c, inv2))
        nY = sum(1 for _, p in w if p == 2)
        sgn = Fraction(-1 if (nY % 2 == 1) else 1)
        add_term(d4, w, c_scale(c_conj(c), sgn * inv2))
    return d4


def build_exact_game_operator():
    """Construct exact G_op = (1/4) sum_{x in {00,01,10,11}} Phi(R1, Q1) Phi(R2, Q2)."""
    G = {}
    challenges = [(A1, A2), (A1P, B2P), (B1P, A2P), (B1, B2)]
    pterms = [(0, 1), (1, 1), (2, -1), (3, 1)]
    for q1, q2 in challenges:
        for p1, s1 in pterms:
            for p2, s2 in pterms:
                w = []
                if p1 != 0:
                    w.append((R1, p1))
                    w.append((q1, p1))
                if p2 != 0:
                    w.append((R2, p2))
                    w.append((q2, p2))
                ph, rw = reduce_word(tuple(w))
                add_term(G, rw, c_scale(ph, Fraction(s1 * s2, 64)))
    return G


def load_cert(cert_path):
    path = Path(cert_path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as fp:
            return json.load(fp)
    with path.open("r", encoding="utf-8") as fp:
        return json.load(fp)


def verify_certificate(cert_path, psd_only=False):
    t0 = time.time()
    print("=== STANDALONE ZERO-FLOAT EXACT NC-SOS VERIFIER ===")
    print(f"Certificate: {cert_path}", flush=True)
    cert = load_cert(cert_path)

    lam = Fraction(int(cert["lambda_cert"][0]), int(cert["lambda_cert"][1]))
    blocks = cert["blocks"]
    print(
        f"Claimed upper bound: lambda_cert = {lam.numerator}/{lam.denominator} "
        f"= {float(lam):.15f} (tier={cert['tier']}, {len(blocks)} blocks)",
        flush=True,
    )

    # Step 1: Exact rational PSD proof on all 28 blocks
    t1 = time.time()
    Z_mats = []
    min_d_float = 1e9
    psd_method = cert.get("psd_method", "ldlt")
    for blk in blocks:
        m = blk["size"]
        Z = [[Fraction(0)] * m for _ in range(m)]
        for i in range(m):
            for idx_j, pair in enumerate(blk["Z_upper"][i]):
                j = i + idx_j
                f = Fraction(int(pair[0]), int(pair[1]))
                Z[i][j] = Z[j][i] = f
        if psd_method == "gershgorin_cholesky":
            r_den = int(blk["R_den"])
            r_den2 = r_den * r_den
            R_up = blk["R_upper_int"]
            R_full = [[0] * m for _ in range(m)]
            for i in range(m):
                for idx_j, val in enumerate(R_up[i]):
                    R_full[i][i + idx_j] = int(val)
            E = [[Fraction(0)] * m for _ in range(m)]
            for i in range(m):
                for j in range(i, m):
                    s = 0
                    lim = i if i < j else j
                    for k in range(lim + 1):
                        a = R_full[k][i]
                        b = R_full[k][j]
                        if a and b:
                            s += a * b
                    val = Z[i][j] - Fraction(s, r_den2)
                    E[i][j] = E[j][i] = val
            for i in range(m):
                off = Fraction(0)
                for j in range(m):
                    if j != i:
                        off += abs(E[i][j])
                margin = E[i][i] - off
                assert margin > 0, f"Gershgorin-Cholesky FAILED on block {blk['name']} row {i}: margin={margin}"
                min_d_float = min(min_d_float, float(margin))
        else:
            ok, min_d = exact_ldlt(Z)
            assert ok, f"LDL^T FAILED on block {blk['name']}: pivot = {min_d}"
            min_d_float = min(min_d_float, float(min_d))
        Z_mats.append(Z)
    print(
        f"[CHECK 1] Exact rational PSD ({psd_method}) on all {len(blocks)} blocks: "
        f"100% STRICTLY PD! min_margin = {min_d_float:.3e} ({time.time() - t1:.2f}s)",
        flush=True,
    )
    if psd_only:
        print(f"[PSD-ONLY] Stopping after Step 1 as requested ({time.time() - t0:.2f}s).")
        return

    # Step 2: Exact Pauli-algebra expansion of S
    t2 = time.time()
    S_expr = {}
    for blk, Z in zip(blocks, Z_mats):
        m = blk["size"]
        gname = blk["group"]
        chi = blk["chi"]
        reps = [tuple((int(q), int(p)) for q, p in u) for u in blk["orbit_reps"]]
        g_imgs = []
        for u in reps:
            pu = real_phase_exact(u)
            imgs = []
            for g_idx in range(len(chi)):
                ph_g, gw = apply_subgroup_elem(u, gname, g_idx)
                imgs.append((c_mul(pu, ph_g), gw))
            g_imgs.append(imgs)

        for i in range(m):
            ui = reps[i]
            ui_dag_ph = c_conj(real_phase_exact(ui))
            ui_rev = ui[::-1]
            for j in range(m):
                zij = Z[i][j]
                if zij == 0:
                    continue
                for g_idx, sgn in enumerate(chi):
                    if sgn == 0:
                        continue
                    g_ph, gw = g_imgs[j][g_idx]
                    ph_m, prod = reduce_word(ui_rev + gw)
                    c0, c1 = 0, 0
                    for q, p in prod:
                        if Q_COORD[q] == 0:
                            c0 ^= p
                        else:
                            c1 ^= p
                    if c0 != 0 or c1 != 0:
                        continue
                    coef = c_scale(c_mul(c_mul(ui_dag_ph, g_ph), ph_m), zij * sgn)
                    add_term(S_expr, prod, coef)

    print(
        f"[CHECK 2] Exact Pauli-algebra expansion of S complete: "
        f"{len(S_expr)} charge-(0,0) words ({time.time() - t2:.2f}s)",
        flush=True,
    )

    # Step 3: Exact sequential Reynolds averaging over G = O_1 x O_2 x V_4 x {id, tau_conj}
    t3 = time.time()
    S_avg = reynolds_average(S_expr)
    print(
        f"[CHECK 3] Exact Reynolds average R_G(S) complete: "
        f"{len(S_avg)} surviving words ({time.time() - t3:.2f}s)",
        flush=True,
    )

    # Step 4: Exact NC-SOS polynomial identity check
    G_op = build_exact_game_operator()
    rem_mode = cert.get("sos_remainder_method", "exact_zero")
    if rem_mode == "exact_zero":
        diff = dict(S_avg)
        add_term(diff, (), (-lam, Fraction(0)))
        for w, c in G_op.items():
            add_term(diff, w, c)
        if len(diff) == 0:
            print("[CHECK 4] EXACT ZERO-FLOAT POLYNOMIAL IDENTITY R_G(S) == lambda_cert * I - G: 100% PASS! (0 residual words)")
            print(f"          UNCONDITIONAL CERTIFIED BOUND: omega*(QCG_2^{{x2}}) <= {lam.numerator}/{lam.denominator} = {float(lam):.15f}")
            print(f"          Total independent verification time: {time.time() - t0:.2f}s")
        else:
            print(f"[FAIL] {len(diff)} nonzero residual words!")
            for w, c in list(diff.items())[:10]:
                print(f"  {w}: {c}")
            sys.exit(1)
    else:
        lam_0 = Fraction(int(cert["lambda_0"][0]), int(cert["lambda_0"][1]))
        E = dict(S_avg)
        for w, c in G_op.items():
            add_term(E, w, c)
        id_coeff = E.pop((), ZERO)
        assert id_coeff == (lam_0, Fraction(0)), f"Identity coeff mismatch: {id_coeff} != {lam_0}"
        for w, c in E.items():
            ph_d, wd = reduce_word(w[::-1])
            expected_cd = c_mul(c_conj(c), ph_d)
            assert E.get(wd, ZERO) == expected_cd, f"Non-Hermitian E at {w}: {E.get(wd, ZERO)} != {expected_cd}"
        R_l1 = Fraction(0)
        for w, (re, im) in E.items():
            R_l1 += abs(re) + abs(im)
        lam_verified = lam_0 + R_l1
        assert lam_verified <= lam, f"Verified bound {float(lam_verified)} > claimed {float(lam)}"
        print("[CHECK 4] EXACT ZERO-FLOAT UNITARY-WORD NC-SOS IDENTITY VERIFIED!")
        print(f"          Residual E = R_G(S) + G - lam_0*I: {len(E)} Hermitian words, R_l1 = {float(R_l1):.3e}")
        print(f"          Exact verified bound lam_0 + R_l1 = {lam_verified.numerator}/{lam_verified.denominator}")
        print(f"                                            = {float(lam_verified):.15f} <= claimed {float(lam):.15f}")
        print(f"          UNCONDITIONAL CERTIFIED BOUND: omega*(QCG_2^{{x2}}) <= {lam.numerator}/{lam.denominator} = {float(lam):.15f}")
        print(f"          Total independent verification time: {time.time() - t0:.2f}s")


def main():
    parser = argparse.ArgumentParser(description="Zero-float pure-stdlib NC-SOS verifier for QCG_2^{x2}.")
    parser.add_argument("certificate", type=Path, help="Path to .json or .json.gz NC-SOS certificate.")
    parser.add_argument(
        "--psd-only",
        action="store_true",
        help="Verify only exact rational strict PD of all 28 blocks (fast sanity check).",
    )
    args = parser.parse_args()
    verify_certificate(args.certificate, psd_only=args.psd_only)


if __name__ == "__main__":
    main()
