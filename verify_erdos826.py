#!/usr/bin/env python3
"""Verifier for the Erdos #826 sharp-constant census extension.

Claim: {1 <= n <= 10^11 : tau(n+k) <= 2k for all k>=1}
     = {1, 2, 4, 6, 12, 36, 60, 72, 420, 4062240},
extending the published census to 10^9 (erdosproblemaday.com/report/826)
by a factor 100, with no new value.

Run: python3 verify_erdos826.py [--quick]
  default: independent Python census to 10^6, C census to 10^9 (control
           against the published list/count), C census to 10^11 (claim),
           direct Python re-check of every listed n and of near misses.
  --quick: same but the C census stops at 10^10 (~25 s here).
Needs Python 3 (standard library) and a C compiler. The C engine
(census.c, next to this file) is compiled with -O3; OpenMP is used if
available and is not required for correctness.
"""
import math
import os
import subprocess
import sys
import tempfile
import time

EXPECTED = [1, 2, 4, 6, 12, 36, 60, 72, 420, 4062240]
# survivors of k=1,2 (total, incl. small n=1,2,4,6); 10^9 value is the
# published one, the rest are regression values from this computation
SURVIVE_K12 = {10**9: 1774614, 10**10: 14155133, 10**11: 115504718}
HERE = os.path.dirname(os.path.abspath(__file__))


def tau_table(limit):
    tau = [0] * (limit + 1)
    for d in range(1, limit + 1):
        for m in range(d, limit + 1, d):
            tau[m] += 1
    return tau


def python_census(limit):
    """Directly from the definition, no candidate filtering."""
    tau = tau_table(limit + int(math.isqrt(limit)) + 2)
    out = []
    for n in range(1, limit + 1):
        kmax = math.isqrt(n) + 1  # tau(m)<=2sqrt(m) covers larger k
        if all(tau[n + k] <= 2 * k for k in range(1, kmax + 1)):
            out.append(n)
    return out


def tau_exact(m):
    t, d = 1, 2
    while d * d <= m:
        if m % d == 0:
            e = 0
            while m % d == 0:
                m //= d
                e += 1
            t *= e + 1
        d += 1 if d == 2 else 2
    if m > 1:
        t *= 2
    return t


def check_n(n):
    return all(tau_exact(n + k) <= 2 * k
               for k in range(1, math.isqrt(n) + 2))


def run_census(exe, lim):
    t0 = time.time()
    out = subprocess.run([exe, str(lim)], capture_output=True, text=True,
                         check=True).stdout.strip().splitlines()
    head = dict(kv.split("=") for kv in out[0].split())
    sols = [int(x) for x in out[1:]]
    return head, sols, time.time() - t0


def main():
    quick = "--quick" in sys.argv
    target = 10**10 if quick else 10**11

    print("1) independent Python census to 10^6 (definition, tau sieve)")
    got = python_census(10**6)
    assert got == [n for n in EXPECTED if n <= 10**6], got
    print("   OK:", got)

    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "census")
        src = os.path.join(HERE, "census.c")
        for flags in (["-O3", "-fopenmp"], ["-O3"]):
            r = subprocess.run(["cc", *flags, "-o", exe, src, "-lm"],
                               capture_output=True, text=True)
            if r.returncode == 0:
                break
        else:
            print(r.stderr)
            return 1

        print("2) C census to 10^9 (control vs published report)")
        head, sols, dt = run_census(exe, 10**9)
        assert sols == EXPECTED, sols
        assert int(head["survive_k12"]) + 4 == SURVIVE_K12[10**9], head
        print(f"   OK in {dt:.1f}s: list and k=1,2 survivor count match")

        print(f"3) C census to {target:.0e} (the claim)")
        head, sols, dt = run_census(exe, target)
        assert sols == EXPECTED, sols
        assert int(head["survive_k12"]) + 4 == SURVIVE_K12[target], head
        print(f"   OK in {dt:.1f}s: no new n; survivors k=1,2: "
              f"{SURVIVE_K12[target]}, k=1,2,4: "
              f"{int(head['survive_k124']) + 4}")

    print("4) direct Python re-check of listed n and near misses")
    assert all(check_n(n) for n in EXPECTED)
    assert not check_n(18) and not check_n(4062241) and not check_n(10**11)
    print("   OK: all ten satisfy every k; 18, 4062241, 10^11 fail")

    print(f"PASS: exactly the ten known n <= {target:.0e} have B(n)=2")
    return 0


if __name__ == "__main__":
    sys.exit(main())
