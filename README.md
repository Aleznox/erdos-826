# Erdős #826 — sharp-constant census extended to 10^11

Erdős #826 asks whether there are infinitely many `n` with
`tau(n+k) << k` for all `k >= 1`, where `tau` is the divisor function.
This package concerns the sharp-constant subproblem: with
`B(n) = sup_k tau(n+k)/k`, one has `B(n) >= 2` for every `n`, and we
compute exactly which `n` attain `B(n) = 2`, i.e.
`tau(n+k) <= 2k` for every `k >= 1`.

## Claim

```
{1 <= n <= 10^11 : B(n) = 2}
  = {1, 2, 4, 6, 12, 36, 60, 72, 420, 4062240}
```

No new value appears between `10^9` and `10^11`. The census to `10^9`
with the same ten values is the working report of
erdosproblemaday.com (2026-07-28, https://erdosproblemaday.com/report/826);
this extends its range by a factor 100. No extension beyond `10^9`
was located in the problem page, its attempts, or web/OEIS searches
on 2026-12-24 (no claim of absolute bibliographic novelty).

Survivor counts (exact): `115,504,718` values `n <= 10^11` survive
`k = 1, 2`; `8,315,429` also survive `k = 4`; ten survive all `k`.
At `10^9` the `k = 1, 2` count `1,774,614` reproduces the published
table, as a control.

## Why the computation is exhaustive

- `tau(m) <= 2*sqrt(m)`, so `k > sqrt(n)+1` is automatic; only
  `1 <= k <= floor(sqrt(n))+1` need testing.
- `k = 1` forces `p = n+1` prime. For `p >= 11`, `k = 2` forces
  `p + 1 = 2q` with `q` prime, so `p = 2q - 1` with `q` an odd prime
  and `p = 1 (mod 4)`. Small `n <= 10` are checked directly.
- A segmented sieve over `p = 1 (mod 4)` marks `p` composite or
  `q = (p+1)/2` composite, enumerating exactly the `k = 1, 2`
  survivors with `p >= 13`.
- `k = 4` is tested next (most selective): `n + 4 = p + 3 = 2^a * s`,
  `s` odd, `a >= 2`; `tau <= 8` iff `s = 1, a <= 7`, or `a <= 3` and
  `s` prime (deterministic Miller–Rabin, bases valid far beyond the
  range used).
- Every remaining `k` is tested by exact trial-division divisor
  counts, aborting as soon as `tau` is certified above `2k`.

## Verify

```
python3 verify_erdos826.py          # full: census to 10^11, ~3-4 min
python3 verify_erdos826.py --quick  # census to 10^10, ~20 s
```

Python 3 standard library plus a C compiler (`census.c` is compiled
by the script; OpenMP used if available, not required). The verifier
also runs an independent Python census to `10^6` straight from the
definition, reproduces the published `10^9` list and survivor count
as a control, and re-checks every listed `n` (and near misses)
directly in Python. It ends with PASS/FAIL.

## Scope

This is a finite census of the sharp constant `2`. It does not prove
the list is complete over all `n`, does not decide whether infinitely
many `n` attain `B(n) = 2`, and does not resolve Erdős #826, which
allows an unspecified constant and remains open.
