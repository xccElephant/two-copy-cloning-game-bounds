#!/usr/bin/env python3
"""
Soundness Regression Test Suite for `scripts/verify_nc_sos.py`.

Uses ONLY the Python 3 standard library. Verifies under BOTH `python3 -I` and
`python3 -O` (ensuring no security-critical check relies on `assert`) that:
  1. The auditor's C04 counterexample claiming omega*(QCG_2^{x2}) <= -7/1 via
     invalid character chi = [-1]*8 is UNCONDITIONALLY REJECTED.
  2. Crafted certificates with non-homomorphic characters, invalid subgroups,
     wrong character lengths, out-of-sector orbit reps (O_X^2 = -1), non-canonical
     or out-of-range orbit reps, unknown psd_method / sos_remainder_method,
     non-PD Z matrices, failing Gershgorin-Cholesky margins, wrong lambda_0,
     or understated lambda_cert are ALL UNCONDITIONALLY REJECTED.
  3. A valid minimal synthetic unitary_word_sos certificate (lambda_cert = 9/1)
     and both archived 28-block certificates (`cert_nc_sos_T2.json.gz` and
     `cert_nc_sos_T3_P01_SameCoord.json.gz`, checked with `--psd-only` here for
     fast CI; full end-to-end verification is run separately) PASS under both
     `python3 -I` and `python3 -O`.
"""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
VERIFIER = REPO_ROOT / "scripts" / "verify_nc_sos.py"
T2_CERT = REPO_ROOT / "certificates" / "cert_nc_sos_T2.json.gz"
T3_CERT = REPO_ROOT / "certificates" / "cert_nc_sos_T3_P01_SameCoord.json.gz"


def run_verifier(flag, cert_path, extra_args=()):
    cmd = [sys.executable, flag, str(VERIFIER), str(cert_path), *extra_args]
    return subprocess.run(cmd, capture_output=True, text=True)


def make_base_valid_cert():
    # Scalar block u = (), Z = [[1]], group = g8, chi = [1]*8.
    # S = 8 * I, R_G(S) = 8 * I. G_op has identity 1/16 and 60 Hermitian words with R_l1 = 15/16.
    # Hence lam_0 = 8 + 1/16 = 129/16, lam_0 + R_l1 = 144/16 = 9/1.
    return {
        "tier": "synthetic_valid_scalar",
        "psd_method": "ldlt",
        "sos_remainder_method": "unitary_word_sos",
        "lambda_cert": [9, 1],
        "lambda_0": [129, 16],
        "blocks": [
            {
                "name": "scalar",
                "size": 1,
                "Z_upper": [[[1, 1]]],
                "group": "g8",
                "chi": [1] * 8,
                "orbit_reps": [[]],
            }
        ],
    }


def negative_cases():
    cases = []

    # 1. Auditor's exact C04 counterexample claiming omega* <= -7/1
    cases.append((
        "C04_auditor_negative_seven",
        {
            "tier": "test",
            "sos_remainder_method": "unitary_word_sos",
            "lambda_cert": [-7, 1],
            "lambda_0": [-127, 16],
            "blocks": [
                {
                    "name": "scalar",
                    "size": 1,
                    "Z_upper": [[[1, 1]]],
                    "group": "g8",
                    "chi": [-1] * 8,
                    "orbit_reps": [[]],
                }
            ],
        },
    ))

    # 2. Non-homomorphic chi with chi[0] == 1 on g8
    c = make_base_valid_cert()
    c["blocks"][0]["chi"] = [1, -1, -1, -1, -1, -1, -1, -1]
    cases.append(("non_homomorphic_chi_g8", c))

    # 3. Non-homomorphic chi on g16 where chi(r1) != chi(r2)
    c = make_base_valid_cert()
    c["blocks"][0]["group"] = "g16"
    c["blocks"][0]["chi"] = [1, 1, 1, -1, 1, -1, -1, -1] * 2
    cases.append(("non_homomorphic_chi_g16_r1_ne_r2", c))

    # 4. Unknown subgroup name
    c = make_base_valid_cert()
    c["blocks"][0]["group"] = "g4"
    cases.append(("unknown_group_name", c))

    # 5. Wrong chi length for g16
    c = make_base_valid_cert()
    c["blocks"][0]["group"] = "g16"
    c["blocks"][0]["chi"] = [1] * 8
    cases.append(("wrong_chi_length_g16", c))

    # 6. Orbit rep in odd-(Y,Z) sector where O_{X,1}^2 acts as -1 (Y_{R1})
    c = make_base_valid_cert()
    c["blocks"][0]["orbit_reps"] = [[[0, 2]]]
    cases.append(("odd_yz_sector_orbit_rep", c))

    # 7. Non-canonical orbit rep (X_{R1} X_{R1})
    c = make_base_valid_cert()
    c["blocks"][0]["orbit_reps"] = [[[0, 1], [0, 1]]]
    cases.append(("non_canonical_orbit_rep", c))

    # 8. Out-of-range qubit index in orbit rep
    c = make_base_valid_cert()
    c["blocks"][0]["orbit_reps"] = [[[10, 1]]]
    cases.append(("out_of_range_qubit", c))

    # 9. Unknown sos_remainder_method
    c = make_base_valid_cert()
    c["sos_remainder_method"] = "unknown_mode"
    cases.append(("unknown_remainder_method", c))

    # 10. Unknown psd_method
    c = make_base_valid_cert()
    c["psd_method"] = "unknown_psd"
    cases.append(("unknown_psd_method", c))

    # 11. Non-PD Z matrix (critical under -O)
    c = make_base_valid_cert()
    c["blocks"][0]["Z_upper"] = [[[-1, 1]]]
    c["lambda_0"] = [-127, 16]
    c["lambda_cert"] = [-7, 1]
    cases.append(("non_pd_Z_ldlt", c))

    # 12. Failing Gershgorin-Cholesky margin (margin == 0, critical under -O)
    c = make_base_valid_cert()
    c["psd_method"] = "gershgorin_cholesky"
    c["blocks"][0]["R_den"] = "1"
    c["blocks"][0]["R_upper_int"] = [[1]]
    cases.append(("zero_gershgorin_margin", c))

    # 13. Claimed lambda_cert strictly below lam_0 + R_l1 (critical under -O)
    c = make_base_valid_cert()
    c["lambda_cert"] = [143, 16]
    cases.append(("understated_lambda_cert", c))

    # 14. Mismatched lambda_0 (critical under -O)
    c = make_base_valid_cert()
    c["lambda_0"] = [1, 16]
    c["lambda_cert"] = [1, 1]
    cases.append(("mismatched_lambda_0", c))

    # 15. Boolean disguised as int in chi
    c = make_base_valid_cert()
    c["blocks"][0]["chi"] = [True] * 8
    cases.append(("bool_in_chi", c))

    return cases


def main():
    failures = []
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)

        # Negative tests: every crafted certificate MUST be rejected under both -I and -O
        for name, payload in negative_cases():
            p = tmp / f"{name}.json"
            p.write_text(json.dumps(payload), encoding="utf-8")
            for flag in ("-I", "-O"):
                res = run_verifier(flag, p)
                if res.returncode == 0:
                    failures.append(f"NEGATIVE TEST FAILED ({name}, python3 {flag}): unexpectedly exited 0!")
                else:
                    err_line = (res.stderr.strip() or res.stdout.strip()).splitlines()[-1]
                    print(f"[PASS REJECT] {name:34s} (python3 {flag}) -> rc={res.returncode}: {err_line}")

        # Positive synthetic test: valid scalar certificate MUST pass under both -I and -O
        p_ok = tmp / "valid_scalar.json"
        p_ok.write_text(json.dumps(make_base_valid_cert()), encoding="utf-8")
        for flag in ("-I", "-O"):
            res = run_verifier(flag, p_ok)
            if res.returncode != 0:
                failures.append(
                    f"POSITIVE SYNTHETIC FAILED (python3 {flag}): rc={res.returncode}\n{res.stdout}\n{res.stderr}"
                )
            else:
                print(f"[PASS ACCEPT] {'valid_scalar_9_over_1':34s} (python3 {flag}) -> rc=0")

    # Archived T2 and T3 certificates: fast Step 0 + Step 1 check under both -I and -O
    for cert_path in (T2_CERT, T3_CERT):
        for flag in ("-I", "-O"):
            res = run_verifier(flag, cert_path, extra_args=("--psd-only",))
            if res.returncode != 0:
                failures.append(
                    f"ARCHIVED PSD-ONLY FAILED ({cert_path.name}, python3 {flag}): rc={res.returncode}\n{res.stderr}"
                )
            else:
                print(f"[PASS ACCEPT] {cert_path.name:34s} (python3 {flag} --psd-only) -> rc=0")

    if failures:
        print("\n=== SOUNDNESS REGRESSION FAILURES ===", file=sys.stderr)
        for msg in failures:
            print(msg, file=sys.stderr)
        sys.exit(1)

    print("\nALL SOUNDNESS REGRESSION TESTS PASSED 100% under both `python3 -I` and `python3 -O`!")


if __name__ == "__main__":
    main()
