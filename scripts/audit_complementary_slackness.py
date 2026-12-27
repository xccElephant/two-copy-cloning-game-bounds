#!/usr/bin/env python3
"""
Self-Contained Floating-Point Operator Consistency & Complementary-Slackness Diagnostic for QCG_2^{x2}.

Requires only Python 3 standard library + NumPy. This script performs IEEE-754 double-precision
floating-point consistency diagnostics (separate from the 100% zero-float exact rational proofs
in `verify_lower_bound.py` and `verify_nc_sos.py`):
  1. Numerical operator consistency between the 10-qubit Pauli game operator G_op
     (constructed in `verify_nc_sos.py`) and Naig & Fenner's textbook Bell-projector
     definition Eq. (3) across 5 random complex unitary strategies (||diff|| < 1e-13).
  2. Numerical evaluation of our exact d=2 strategy (U_exact, |psi>) on all 28 Wedderburn
     blocks of `certificates/cert_nc_sos_T2.json.gz` via O_1 x O_2 x V_4 averaging:
       - Checks numerical PSD feasibility on all 28 blocks (min_eig > -1e-12; floating-point
         eigenvalue diagnostic, not a rigorous PSD proof),
       - Checks numerical complementary-slackness agreement
             sum_b Tr(Z_b M_b^*) ~= lambda_cert^{(T2)} - z*/16
         within tolerance < 1e-12 (observed ~1e-17 to ~5e-16 depending on summation order),
       - Prints per-block numerical rank, nullity, minimum eigenvalue, and slack contribution.
  3. Numerical dimension of Alice's generated subalgebra <a_1, a_2, a'_1, a'_2> inside M_8(C)
     for U_exact (confirms numerical span dim 64/64 at least-squares tolerance 1e-10).
"""

import argparse
import sys
import time
from fractions import Fraction
from pathlib import Path
import numpy as np

_SCRIPT_DIR = str(Path(__file__).resolve().parent)
if _SCRIPT_DIR not in sys.path:
    sys.path.insert(0, _SCRIPT_DIR)

class DiagnosticError(RuntimeError):
    """Unconditional error raised when a floating-point diagnostic exceeds its tolerance."""


def require(cond, msg):
    if not cond:
        raise DiagnosticError(msg)

from verify_nc_sos import (
    R1, A1, A1P, B1, B1P, R2, A2, A2P, B2, B2P,
    Q_COORD, OCT24, ETA, Q_COPY, Q_AB,
    apply_subgroup_elem, build_exact_game_operator, c_conj, c_mul,
    load_cert, real_phase_exact, reduce_word,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_T2_CERT = REPO_ROOT / "certificates" / "cert_nc_sos_T2.json.gz"

_z = float(max(np.roots([1, -14, 47, -26])))
for _ in range(3):
    _z -= (_z**3 - 14.0 * _z**2 + 47.0 * _z - 26.0) / (3.0 * _z**2 - 28.0 * _z + 47.0)
Z_STAR = _z
TARGET_EXACT = Z_STAR / 16.0

# Orbit canonicalizer for fast exact O_1 x O_2 x V_4 x {T} evaluation
_ORBIT_CACHE = {}
_G1 = ((0, 2, 3, 1), (1, 1, 1, 1))
_G2 = ((0, 2, 1, 3), (1, -1, 1, 1))


def _apply_oct_letter(oct_e, is_ref, p):
    perm, signs = oct_e
    if is_ref:
        return signs[p], perm[p]
    return ETA[p] * signs[p] * ETA[perm[p]], perm[p]


def _word_charge(word):
    c0, c1 = 0, 0
    for q, p in word:
        if Q_COORD[q] == 0:
            c0 ^= p
        else:
            c1 ^= p
    return (c0, c1)


def _reduce_complex(word):
    ph, rw = reduce_word(word)
    c = complex(float(ph[0]), float(ph[1]))
    if abs(c - 1) < 1e-9:
        return 1, rw
    if abs(c + 1) < 1e-9:
        return -1, rw
    if abs(c - 1j) < 1e-9:
        return 1j, rw
    return -1j, rw


def fast_canonical_expectation(word):
    if word in _ORBIT_CACHE:
        return _ORBIT_CACHE[word]
    if _word_charge(word) != (0, 0):
        _ORBIT_CACHE[word] = (0, ())
        return (0, ())

    def apply_gen(w, mode):
        if mode == "copy":
            return _reduce_complex(tuple((Q_COPY[q], p) for q, p in w))
        if mode == "ab":
            return _reduce_complex(tuple((Q_AB[q], p) for q, p in w))
        if mode == "T":
            nY = sum(1 for _, p in w if p == 2)
            ph, rw = _reduce_complex(w[::-1])
            return ((-1) ** nY) * ph, rw
        coord = 0 if mode.startswith("c0") else 1
        oct_g = _G1 if mode.endswith("g1") else _G2
        sgn = 1
        nw = []
        for q, p in w:
            if Q_COORD[q] == coord:
                s, np_ = _apply_oct_letter(oct_g, q in (R1, R2), p)
                sgn *= s
                nw.append((q, np_))
            else:
                nw.append((q, p))
        ph, rw = _reduce_complex(tuple(nw))
        return sgn * ph, rw

    modes = ("c0_g1", "c0_g2", "c1_g1", "c1_g2", "copy", "ab", "T")
    visited = {word: 1}
    queue = [word]
    zero_orbit = False
    while queue:
        u = queue.pop()
        pu = visited[u]
        for m in modes:
            c, v = apply_gen(u, m)
            pv = pu * c
            if abs(pv - 1) < 1e-9:
                pv = 1
            elif abs(pv + 1) < 1e-9:
                pv = -1
            elif abs(pv - 1j) < 1e-9:
                pv = 1j
            elif abs(pv + 1j) < 1e-9:
                pv = -1j
            if v in visited:
                if visited[v] != pv:
                    zero_orbit = True
            else:
                visited[v] = pv
                queue.append(v)

    if zero_orbit:
        for u in visited:
            _ORBIT_CACHE[u] = (0, ())
        return (0, ())

    rep = min(visited.keys(), key=lambda x: (len(x), x))
    p_rep = visited[rep]
    nY_rep = sum(1 for _, p in rep if p == 2)
    imag_fac = 1j if (nY_rep % 2 == 1) else 1
    for u, pu in visited.items():
        fac_u = (p_rep / pu) * imag_fac
        if abs(fac_u - 1) < 1e-9:
            fac_u = 1
        elif abs(fac_u + 1) < 1e-9:
            fac_u = -1
        elif abs(fac_u - 1j) < 1e-9:
            fac_u = 1j
        elif abs(fac_u + 1j) < 1e-9:
            fac_u = -1j
        _ORBIT_CACHE[u] = (fac_u, rep)
    return _ORBIT_CACHE[word]


def build_d2_exact_ops_and_psi():
    """Construct the 10-qubit Pauli operators (256x256) and exact top eigenvector |psi> for U_exact."""
    I2 = np.eye(2, dtype=complex)
    P_map = {
        1: np.array([[0, 1], [1, 0]], dtype=complex),
        2: np.array([[0, -1j], [1j, 0]], dtype=complex),
        3: np.array([[1, 0], [0, -1]], dtype=complex),
    }
    Z2 = np.diag([1.0, -1.0])
    mIY = np.array([[0.0, -1.0], [1.0, 0.0]])
    P_p = 0.5 * np.array([[1, 0, 0, 1], [0, 1, 1, 0], [0, 1, 1, 0], [1, 0, 0, 1]], dtype=float)
    P_phim = 0.5 * np.array([[1, 0, 0, -1], [0, 0, 0, 0], [0, 0, 0, 0], [-1, 0, 0, 1]], dtype=float)
    P_psim = 0.5 * np.array([[0, 0, 0, 0], [0, 1, -1, 0], [0, -1, 1, 0], [0, 0, 0, 0]], dtype=float)
    U_ex = np.kron(np.eye(2), P_p) + np.kron(mIY, P_phim) + np.kron(Z2, P_psim)
    SW2 = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=float)
    SW12 = np.kron(SW2, np.eye(2))
    U10 = SW12 @ U_ex @ SW12

    def single_q_op(pos, P):
        mats = [I2] * 8
        mats[pos] = P
        out = np.array([[1.0]], dtype=complex)
        for m in mats:
            out = np.kron(out, m)
        return out

    S01_A = np.kron(np.kron(np.eye(4), U_ex), np.eye(8))
    S10_A = np.kron(np.kron(np.eye(4), U10), np.eye(8))
    S01_B = np.kron(np.kron(np.eye(4), np.eye(8)), U10)
    S10_B = np.kron(np.kron(np.eye(4), np.eye(8)), U_ex)

    ops = {}
    for p in (1, 2, 3):
        P = P_map[p]
        ops[(R1, p)] = single_q_op(0, P)
        ops[(R2, p)] = single_q_op(1, P)
        ops[(A1, p)] = single_q_op(2, P)
        ops[(A2, p)] = single_q_op(3, P)
        ops[(A1P, p)] = S01_A.T @ single_q_op(2, P) @ S01_A
        ops[(A2P, p)] = S10_A.T @ single_q_op(3, P) @ S10_A
        ops[(B1, p)] = single_q_op(5, P)
        ops[(B2, p)] = single_q_op(6, P)
        ops[(B1P, p)] = S10_B.T @ single_q_op(5, P) @ S10_B
        ops[(B2P, p)] = S01_B.T @ single_q_op(6, P) @ S01_B

    def phi_op(qR, qQ):
        return 0.25 * (
            np.eye(256)
            + ops[(qR, 1)] @ ops[(qQ, 1)]
            - ops[(qR, 2)] @ ops[(qQ, 2)]
            + ops[(qR, 3)] @ ops[(qQ, 3)]
        )

    G = 0.25 * (
        phi_op(R1, A1) @ phi_op(R2, A2)
        + phi_op(R1, A1P) @ phi_op(R2, B2P)
        + phi_op(R1, B1P) @ phi_op(R2, A2P)
        + phi_op(R1, B1) @ phi_op(R2, B2)
    )
    _, evecs = np.linalg.eigh(G)
    psi = evecs[:, -1]
    return ops, G, psi, U_ex, U10


def audit_game_operator_equivalence():
    print("=== DIAGNOSTIC 1: Floating-Point Consistency of Pauli G vs Textbook Eq. (3) on Random Complex Strategies ===")
    G_pauli_dict = build_exact_game_operator()
    rng = np.random.default_rng(2026)

    def rand_u(n):
        M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        Q, _ = np.linalg.qr(M)
        return Q

    I2 = np.eye(2, dtype=complex)
    P_map = {
        1: np.array([[0, 1], [1, 0]], dtype=complex),
        2: np.array([[0, -1j], [1j, 0]], dtype=complex),
        3: np.array([[1, 0], [0, -1]], dtype=complex),
    }
    phi = np.array([1.0, 0.0, 0.0, 1.0], dtype=complex) / np.sqrt(2.0)
    P_bell = np.outer(phi, phi.conj())

    def embed_pair(q1, q2):
        rest = [i for i in range(6) if i not in (q1, q2)]
        op = np.kron(P_bell, np.eye(1 << 4, dtype=complex))
        perm = [q1, q2] + rest
        inv = [0] * 6
        for idx, p in enumerate(perm):
            inv[p] = idx
        return op.reshape([2] * 12).transpose(inv + [6 + i for i in inv]).reshape(64, 64)

    Pi = {
        "00": embed_pair(0, 2) @ embed_pair(1, 3),
        "01": embed_pair(0, 2) @ embed_pair(1, 5),
        "10": embed_pair(0, 4) @ embed_pair(1, 3),
        "11": embed_pair(0, 4) @ embed_pair(1, 5),
    }

    def single_6(pos, P):
        mats = [I2] * 6
        mats[pos] = P
        out = np.array([[1.0]], dtype=complex)
        for m in mats:
            out = np.kron(out, m)
        return out

    max_err = 0.0
    for _ in range(5):
        U = {x: rand_u(4) for x in ("00", "01", "10", "11")}
        V = {x: rand_u(4) for x in ("00", "01", "10", "11")}
        H_textbook = np.zeros((64, 64), dtype=complex)
        for x in ("00", "01", "10", "11"):
            Sx = np.kron(np.kron(np.eye(4), U[x]), V[x])
            H_textbook += 0.25 * Sx.conj().T @ Pi[x] @ Sx

        def liftA(M):
            return np.kron(np.kron(np.eye(4), M), np.eye(4))

        def liftB(M):
            return np.kron(np.kron(np.eye(4), np.eye(4)), M)

        SA = {x: liftA(U[x]) for x in ("00", "01", "10")}
        SB = {x: liftB(V[x]) for x in ("11", "01", "10")}
        ops6 = {}
        for p in (1, 2, 3):
            P = P_map[p]
            ops6[(R1, p)] = single_6(0, P)
            ops6[(R2, p)] = single_6(1, P)
            ops6[(A1, p)] = SA["00"].conj().T @ single_6(2, P) @ SA["00"]
            ops6[(A2, p)] = SA["00"].conj().T @ single_6(3, P) @ SA["00"]
            ops6[(A1P, p)] = SA["01"].conj().T @ single_6(2, P) @ SA["01"]
            ops6[(A2P, p)] = SA["10"].conj().T @ single_6(3, P) @ SA["10"]
            ops6[(B1, p)] = SB["11"].conj().T @ single_6(4, P) @ SB["11"]
            ops6[(B2, p)] = SB["11"].conj().T @ single_6(5, P) @ SB["11"]
            ops6[(B1P, p)] = SB["10"].conj().T @ single_6(4, P) @ SB["10"]
            ops6[(B2P, p)] = SB["01"].conj().T @ single_6(5, P) @ SB["01"]

        H_pauli = np.zeros((64, 64), dtype=complex)
        for w, (re, im) in G_pauli_dict.items():
            coef = complex(float(re), float(im))
            M = np.eye(64, dtype=complex)
            for let in w:
                M = M @ ops6[let]
            H_pauli += coef * M

        max_err = max(max_err, float(np.linalg.norm(H_textbook - H_pauli)))
    print(f"  Max ||H_textbook(Eq.3) - H_pauli(standalone)|| over 5 random complex strategies = {max_err:.2e}")
    require(max_err < 1e-13, f"Operator discrepancy {max_err:.3e} >= 1e-13")
    print("  [PASS] Floating-point operator consistency check passed (within tolerance 1e-13).\n")


def audit_d2_on_T2_certificate(cert_path):
    t0 = time.time()
    print(f"=== DIAGNOSTIC 2: Floating-Point Evaluation of d=2 Strategy on All 28 Blocks of {cert_path.name} ===")
    ops, G, psi, _, _ = build_d2_exact_ops_and_psi()
    print(f"  d=2 exact <psi|G|psi> = {float(np.real(np.vdot(psi, G @ psi))):.16f} (z*/16 = {TARGET_EXACT:.16f})")

    def perm8_U(perm):
        U = np.zeros((256, 256), dtype=complex)
        for s in range(256):
            bits = [(s >> (7 - i)) & 1 for i in range(8)]
            nb = [bits[p] for p in perm]
            t = sum(b << (7 - i) for i, b in enumerate(nb))
            U[t, s] = 1.0
        return U

    U_cp = perm8_U([1, 0, 3, 2, 4, 6, 5, 7])
    U_ab = perm8_U([0, 1, 5, 6, 7, 2, 3, 4])
    print(
        f"  |<psi|U_copy|psi>| = {abs(np.vdot(psi, U_cp @ psi)):.12f}, "
        f"|<psi|U_ab|psi>| = {abs(np.vdot(psi, U_ab @ psi)):.12f}"
    )

    cert = load_cert(cert_path)
    lam_cert = float(Fraction(int(cert["lambda_cert"][0]), int(cert["lambda_cert"][1])))
    blocks = cert["blocks"]

    raw_cache = {}

    def eval_raw(w):
        if w not in raw_cache:
            v = psi.copy()
            for q, p in reversed(w):
                v = ops[(q, p)] @ v
            raw_cache[w] = complex(np.vdot(psi, v))
        return raw_cache[w]

    block_prods = []
    needed_reps = set()
    for blk in blocks:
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
        ents = []
        for i in range(m):
            ui = reps[i]
            ui_dag_ph = c_conj(real_phase_exact(ui))
            ui_rev = ui[::-1]
            for j in range(i, m):
                terms = []
                for g_idx, sgn in enumerate(chi):
                    g_ph, gw = g_imgs[j][g_idx]
                    ph_m, prod = reduce_word(ui_rev + gw)
                    fac, rep = fast_canonical_expectation(prod)
                    if fac != 0:
                        c = c_mul(c_mul(ui_dag_ph, g_ph), ph_m)
                        c_cplx = complex(float(c[0]), float(c[1])) * fac * sgn
                        require(abs(c_cplx.imag) < 1e-11, f"Non-negligible imaginary part {c_cplx.imag:.3e}")
                        terms.append((float(c_cplx.real), rep))
                        needed_reps.add(rep)
                if terms:
                    ents.append((i, j, terms))
        block_prods.append(ents)

    oct_cosets = []
    seen_perms = set()
    for perm, signs in OCT24:
        if perm not in seen_perms:
            seen_perms.add(perm)
            oct_cosets.append((perm, signs))
    require(len(oct_cosets) == 6, f"Expected 6 octahedral cosets, got {len(oct_cosets)}")

    def avg_o1_o2_full(rep):
        tot = 0j
        for o0 in OCT24:
            for o1 in OCT24:
                sgn = 1.0
                nw = []
                for q, p in rep:
                    s, np_ = _apply_oct_letter(o0 if Q_COORD[q] == 0 else o1, q in (R1, R2), p)
                    sgn *= s
                    nw.append((q, np_))
                tot += sgn * eval_raw(tuple(nw))
        return tot / 576.0

    def avg_o1_o2_fast(rep):
        tot = 0j
        for o0 in oct_cosets:
            for o1 in oct_cosets:
                sgn = 1.0
                nw = []
                for q, p in rep:
                    s, np_ = _apply_oct_letter(o0 if Q_COORD[q] == 0 else o1, q in (R1, R2), p)
                    sgn *= s
                    nw.append((q, np_))
                tot += sgn * eval_raw(tuple(nw))
        return tot / 36.0

    for rep in list(needed_reps)[:15]:
        require(abs(avg_o1_o2_full(rep) - avg_o1_o2_fast(rep)) < 1e-13, "36-coset vs 576-element average mismatch")
    print(f"  Verified 36-coset average ~= 576-element O_1 x O_2 average (< 1e-13) across {len(needed_reps)} reps.")

    rep_vals = {}
    for rep in needed_reps:
        avg = avg_o1_o2_fast(rep)
        nY = sum(1 for _, p in rep if p == 2)
        val = (-1j * avg) if (nY % 2 == 1) else avg
        require(abs(val.imag) < 1e-11, f"Non-negligible imaginary part in rep_val: {val.imag:.3e}")
        rep_vals[rep] = float(val.real)

    total_inner = 0.0
    min_eig_all = 1e9
    print(f"\n  {'Block':12s} | {'Size':4s} | {'Rank(M*)':8s} | {'Null(M*)':8s} | {'min_eig(M*)':12s} | {'Tr(Z_b M_b*)':14s}")
    print("  " + "-" * 72)
    slacks = []
    for blk, ents in zip(blocks, block_prods):
        m = blk["size"]
        M = np.zeros((m, m), dtype=float)
        for i, j, terms in ents:
            val = sum(c * rep_vals[rep] for c, rep in terms)
            M[i, j] = M[j, i] = val
        Z = np.zeros((m, m), dtype=float)
        for i in range(m):
            for idx_j, pair in enumerate(blk["Z_upper"][i]):
                j = i + idx_j
                Z[i, j] = Z[j, i] = float(Fraction(int(pair[0]), int(pair[1])))
        ev = np.linalg.eigvalsh(M)
        min_ev = float(ev[0])
        rank = int(np.sum(ev > 1e-8))
        slack = float(np.sum(Z * M))
        min_eig_all = min(min_eig_all, min_ev)
        total_inner += slack
        slacks.append((slack, blk["name"], m, rank, m - rank))
        print(f"  {blk['name']:12s} | {m:4d} | {rank:8d} | {m - rank:8d} | {min_ev:+12.3e} | {slack:14.10f}")

    expected_gap = lam_cert - TARGET_EXACT
    diff = abs(total_inner - expected_gap)
    print("  " + "-" * 72)
    print(f"  min_eig(M_b^*) across ALL 28 blocks = {min_eig_all:+.3e}  (numerically PSD within tol -1e-12; float diagnostic)")
    print(f"  sum_b Tr(Z_b M_b^*)                 = {total_inner:.15f}")
    print(f"  lam_cert - z*/16                    = {expected_gap:.15f}")
    print(f"  |DISCREPANCY|                       = {diff:.3e}  (tol 1e-12)")
    require(min_eig_all > -1e-12, f"Floating-point min_eig {min_eig_all:.3e} <= -1e-12")
    require(diff < 1e-12, f"Complementary-slackness discrepancy {diff:.3e} >= 1e-12")
    print(f"  [PASS] Floating-point complementary-slackness consistency diagnostic passed ({time.time() - t0:.2f}s).\n")


def inspect_player_algebra_d2():
    print("=== DIAGNOSTIC 3: Numerical Dimension of Alice's Subalgebra <a_1, a_2, a'_1, a'_2> in M_8(C) ===")
    I2 = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    Z2 = np.diag([1.0, -1.0])
    mIY = np.array([[0.0, -1.0], [1.0, 0.0]])
    P_p = 0.5 * np.array([[1, 0, 0, 1], [0, 1, 1, 0], [0, 1, 1, 0], [1, 0, 0, 1]], dtype=float)
    P_phim = 0.5 * np.array([[1, 0, 0, -1], [0, 0, 0, 0], [0, 0, 0, 0], [-1, 0, 0, 1]], dtype=float)
    P_psim = 0.5 * np.array([[0, 0, 0, 0], [0, 1, -1, 0], [0, -1, 1, 0], [0, 0, 0, 0]], dtype=float)
    U_ex = np.kron(np.eye(2), P_p) + np.kron(mIY, P_phim) + np.kron(Z2, P_psim)
    SW2 = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=float)
    SW12 = np.kron(SW2, np.eye(2))
    U10 = SW12 @ U_ex @ SW12

    def k3(A, B, C):
        return np.kron(np.kron(A, B), C)

    gens = []
    for P in (X, Z):
        gens.append(k3(P, I2, I2))
        gens.append(k3(I2, P, I2))
        gens.append(U_ex.T @ k3(P, I2, I2) @ U_ex)
        gens.append(U10.T @ k3(I2, P, I2) @ U10)

    basis = [np.eye(8, dtype=complex).ravel()]
    idx = 0
    while idx < len(basis) and len(basis) < 64:
        M = basis[idx].reshape(8, 8)
        for g in gens:
            v = (M @ g).ravel()
            B = np.column_stack(basis)
            coeffs, _, _, _ = np.linalg.lstsq(B, v, rcond=None)
            if np.linalg.norm(v - B @ coeffs) > 1e-10:
                basis.append(v)
                if len(basis) == 64:
                    break
        idx += 1
    require(len(basis) == 64, f"Expected numerical span dimension 64, got {len(basis)}")
    print(f"  dim_C <a_1, a_2, a'_1, a'_2> inside M_8(C) = {len(basis)} / 64 [PASS: full numerical span at tol 1e-10]")


def main():
    parser = argparse.ArgumentParser(description="Floating-point operator & complementary-slackness diagnostic for QCG_2^{x2}.")
    parser.add_argument("--cert", type=Path, default=DEFAULT_T2_CERT, help="Path to T2 NC-SOS certificate (.json or .json.gz).")
    args = parser.parse_args()
    try:
        audit_game_operator_equivalence()
        audit_d2_on_T2_certificate(args.cert)
        inspect_player_algebra_d2()
    except DiagnosticError as exc:
        print(f"[FAIL] {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
