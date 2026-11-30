#!/usr/bin/env python3
"""Finite mpmath sentinels for DynJ15; never a proof of a limit or onset."""
import argparse
import sys

import mpmath as mp

mp.mp.dps = 70


def f_pos(l, j):
    return 1 / (1 + (2 * mp.pi * j * l) ** 2)


def f_neg(l, j):
    return 1 / (1 + (mp.pi * j * l) ** 2)


def transfer(l, j):
    return f_pos(l, j) - f_neg(l, j) / 8


def report(name, ok):
    print(("PASS" if ok else "FAIL") + ": " + name)
    return bool(ok)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mutant",
        choices=("none", "kappa", "dominance", "scale", "tail", "telescoping", "rayleigh"),
        default="none",
    )
    mutant = parser.parse_args().mutant
    all_ok = True

    # The family has Lambda_+=1, Lambda_-=1/8, Omega_-/Omega_+=2.
    kappa = mp.mpf(1) / 4
    eta = 1 - (mp.mpf(1) / 8) / kappa
    kappa_check = mp.mpf(3) / 4 if mutant == "kappa" else kappa
    all_ok &= report(
        "fixed signed strengths and co-scaled J10a kappa, eta",
        kappa_check == mp.mpf(1) / 4 and eta == mp.mpf(1) / 2,
    )

    # Sample the exact J10a even and odd dominance inequalities at t_j,
    # for finitely many transfer indices. The theorem itself is not sampled.
    eta_check = mp.mpf("0.9") if mutant == "dominance" else eta
    dominance_ok = True
    for j in (2, 3, 7):
        for a in range(0, 25):
            fa = transfer(a, j)
            fpa = f_pos(a, j)
            if not (eta_check * fpa <= fa <= fpa):
                dominance_ok = False
            for b in range(a + 1, 25):
                fb = transfer(b, j)
                fpb = f_pos(b, j)
                d = fa - fb
                dp = fpa - fpb
                if not (d > 0 and eta_check * dp <= d <= dp):
                    dominance_ok = False
    all_ok &= report("finite J10a signed transfer and difference sentinels", dominance_ok)

    # j^2*F_1 converges to 1/(8*pi^2); one large finite j is only a sentinel.
    j_scale = mp.mpf(512)
    scaled = j_scale**2 * transfer(1, j_scale)
    expected = 1 / (4 * mp.pi**2) if mutant == "scale" else 1 / (8 * mp.pi**2)
    scale_ok = abs(scaled / expected - 1) < mp.mpf("1e-6")
    all_ok &= report("finite first-transfer asymptotic coefficient sentinel", scale_ok)

    # The analytic proof uses Delta_m/F_1 <= 15/m^3. Check finite samples only.
    tail_constant = mp.mpf(1) if mutant == "tail" else mp.mpf(15)
    tail_ok = True
    for j in (2, 7, 64):
        eps = transfer(1, j)
        for m in range(1, 129):
            delta = transfer(m, j) - transfer(m + 1, j)
            if not (delta >= 0 and delta / eps <= tail_constant / m**3):
                tail_ok = False
    all_ok &= report("finite Delta_m/F_1 cubic-tail sentinels", tail_ok)

    # Finite telescoping with an explicit remainder, evaluated at high precision.
    telescope_ok = True
    for j in (2, 11):
        partial = transfer(0, j) - transfer(1, j)
        for m in range(1, 41):
            partial += transfer(m, j) - transfer(m + 1, j)
        remainder = mp.mpf(0) if mutant == "telescoping" else transfer(41, j)
        telescope_ok &= abs(partial + remainder - transfer(0, j)) < mp.mpf("1e-60")
    all_ok &= report("finite signed normal-row telescoping identity", telescope_ok)

    # One-frequency diagonal Rayleigh sentinel with the limiting normal scale r=1.
    rayleigh_ok = True
    strength = mp.mpf(7) / 8
    for j in (32, 256):
        eps = transfer(1, j)
        diagonal = strength - eps if mutant == "rayleigh" else strength + eps
        quotient = diagonal / strength
        rayleigh_ok &= quotient > 1 and abs((quotient - 1) - eps / strength) < mp.mpf("1e-60")
    all_ok &= report("finite signed even-diagonal Rayleigh excess sentinel", rayleigh_ok)

    print("MEASUREMENT ONLY: no normal branch, continuum limit, compactness, or onset crossing was computed.")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
