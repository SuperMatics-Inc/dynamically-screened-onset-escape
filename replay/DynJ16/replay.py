#!/usr/bin/env python3
"""Finite algebra sentinels for DynJ16; not a branch, limit, or onset proof."""
import argparse
import sys

import mpmath as mp

mp.mp.dps = 70
LAMBDA = mp.mpf(1)
NU = mp.mpf(1) / 4
S = LAMBDA - NU
XI = mp.mpf(1) / 4
C = 2 * mp.pi


def fast(l, j):
    return 1 / (1 + (C * j * l) ** 2)


def slow(l, j):
    t = mp.mpf(j) ** 4
    return XI**2 / (XI**2 + (C * t * l) ** 2)


def transfer(l, j):
    return LAMBDA * fast(l, j) - NU * slow(l, j)


def difference(l, j):
    return transfer(l, j) - transfer(l + 1, j)


def report(name, ok):
    print(("PASS" if ok else "FAIL") + ": " + name)
    return bool(ok)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mutant",
        choices=("net", "monotonicity", "envelope", "floor", "scale", "tail", "telescope", "rayleigh"),
    )
    mutant = parser.parse_args().mutant
    all_ok = True

    tested_net = -S if mutant == "net" else S
    all_ok &= report("explicit positive net-strength hypothesis", tested_net > 0)

    monotone = True
    for j in (4, 8, 16):
        for l in range(0, 65):
            monotone &= transfer(l, j) > 0 and difference(l, j) > 0
    if mutant == "monotonicity":
        monotone = all(transfer(l, 4) > 0 and difference(l, 4) < 0 for l in range(65))
    all_ok &= report("finite direct signed-transfer positivity and monotonicity", monotone)

    envelope_ok = True
    for j in (4, 16):
        for a in range(0, 18):
            for b in range(a + 1, 20):
                signed = transfer(a, j) - transfer(b, j)
                upper = LAMBDA * (fast(a, j) - fast(b, j))
                if not (0 <= signed <= upper):
                    envelope_ok = False
    if mutant == "envelope":
        signed = transfer(1, 4) - transfer(2, 4)
        upper = LAMBDA * (fast(1, 4) - fast(2, 4))
        envelope_ok = 0 <= signed <= upper / 2
    all_ok &= report("finite positive-envelope majorization sentinels", envelope_ok)

    floor_ok = True
    for j in (4, 8, 16):
        for n in (0, 1, 4, 20):
            diagonal = S - transfer(2 * n + 1, j)
            floor_ok &= diagonal >= S / 2
    if mutant == "floor":
        floor_ok = all(S - transfer(2 * n + 1, 4) >= S for n in (0, 1, 4, 20))
    all_ok &= report("finite actual signed diagonal-floor sentinels", floor_ok)

    j_scale = mp.mpf(512)
    scaled = j_scale**2 * transfer(1, j_scale)
    expected = LAMBDA / (8 * mp.pi**2) if mutant == "scale" else LAMBDA / (4 * mp.pi**2)
    scale_ok = abs(scaled / expected - 1) < mp.mpf("1e-6")
    all_ok &= report("finite first-transfer j^2 asymptotic-coefficient sentinel", scale_ok)

    tail_ok = True
    tail_constant = mp.mpf(1) if mutant == "tail" else mp.mpf(24)
    for j in (8, 32):
        eps = transfer(1, j)
        for m in range(1, 129):
            tail_ok &= difference(m, j) / eps <= tail_constant / (m + 1) ** 3
    all_ok &= report("finite signed Delta_m/epsilon cubic-tail sentinels", tail_ok)

    telescope_ok = True
    for j in (4, 16):
        last = 256
        partial = mp.fsum(difference(m, j) for m in range(1, last + 1))
        remainder = transfer(last + 1, j)
        if mutant == "telescope":
            remainder = mp.mpf(0)
        telescope_ok &= abs(partial + remainder - transfer(1, j)) < mp.mpf("1e-60")
    all_ok &= report("finite signed normal-row telescoping identity", telescope_ok)

    rayleigh_ok = True
    for j in (32, 256):
        eps = transfer(1, j)
        quotient = (1 + eps / S)
        threshold = 1 + (2 if mutant == "rayleigh" else 0) * eps / S
        rayleigh_ok &= quotient > threshold
        if mutant != "rayleigh":
            rayleigh_ok &= abs((quotient - 1) - eps / S) < mp.mpf("1e-60")
    all_ok &= report("finite n=0 signed even-diagonal Rayleigh sentinel", rayleigh_ok)

    print("MEASUREMENT ONLY: no actual normal branch, infinite limit, compactness, or crossing was computed.")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
