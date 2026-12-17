# Divisor Sum Sprint — exact sigma(X) under 2^62 at ~18ms per hard semiprime

[![make.fun competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/kampungamanah/divisor-sprint-b24/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/kampungamanah/divisor-sprint-b24/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

A make.fun entry for **Divisor Sum Sprint: Fastest Python** ($2.01,
deadline 2026-12-20T00:00Z). Input: N (1–128), then N integers X with
2 ≤ X ≤ 2^62 − 1. Output: sigma(X) — the sum of all positive divisors —
one exact decimal per line. Passing entries are ranked by CPU time
against a do-nothing control, so the design rule is simple: never trade
a correct answer for speed, then spend the remaining effort making the
factorisation cheap.

## Timings (CPU time, best of repeated runs, Python 3.12 on this VM)

| Workload | CPU |
|---|---|
| Full 128-number kit test (p2-full), solve only | 85ms |
| Same test, whole run incl. interpreter start | 132ms |
| Practice test, 49 mixed numbers (p1) | 55ms |
| 128 primes just under 2^62 | 16ms (122µs each) |
| One balanced semiprime, factors near 2^31 | 18ms |
| Interpreter start + trivial input (baseline) | 49ms |

For scale, the kit's reference program took 0.15–0.26s wall per public
example on make.fun's graders, and the per-test cap is 1.4s. Hidden
tests carry at most about seven hard semiprimes apiece, putting the
rho share of a worst-case test near 0.13s.

## Why factorisation is the whole contest

sigma(X) = ∏ (p^(e+1) − 1)/(p − 1), so every answer stands or falls
with the factorisation of a 62-bit integer, and the sealed tests aim at
each weak spot in turn: strong pseudoprimes that defeat small
Miller-Rabin base sets, Carmichael numbers, squares of 31-bit primes,
prime powers like 3^39, smooth composites whose answers overflow
2^64, and a handful of semiprimes with both factors above 2^28.
`main.py` answers each class with the cheapest exact method:

- **Small factors leave through batched gcds.** The primes below 1000
  sit in chunks whose product fits under 2^62; a single C-level
  `gcd(candidate, chunk_product)` tells whether any prime in the chunk
  divides the candidate, and only then does per-prime division run.
  Smooth numbers are fully factored here without touching rho.
- **Small leftovers are prime for free.** Once every prime under 1000
  is excluded, a remainder below 1009² must be prime — a composite
  would need two factors of 1009 or more — so it skips primality
  testing altogether.
- **Squares are peeled, not searched.** An exact `isqrt` check runs
  before rho, so (2^31 − 1)² costs one square root instead of tens of
  thousands of rho steps; the root is factored once and its exponents
  doubled.
- **Primality is deterministic.** Miller-Rabin bases grow with the
  input size and finish at Sinclair's seven bases
  (2, 325, 9375, 28178, 450775, 9780504, 1795265022), proven exact
  below 2^64. The tests' pseudoprimes — 2047, 3215031751,
  341550071728321, 585226005592931977 — exist to catch entries that
  stop at a handful of small bases; this one does not.
- **Rho handles the rest, Brent-style.** The anchor teleports to
  powers of two while differences (x − y) accumulate into a product
  reduced modulo n once per eight steps — the inner loop is unrolled
  eight-wide — with one gcd per 256 steps. A batch that captures both
  factors is replayed step by step; a cycle that closes empty (the
  tests plant numbers where x² + 1 from 2 does exactly that) advances
  the constant along a fixed ladder c = 1, 2, 3, …, keeping both
  graded runs byte-identical.

Answers are assembled in exact big integers (several pass 2^64), and
repeated inputs inside one test are memoised.

## How it was verified

- The four kit examples (short, edges, practice, full) match their
  reference outputs byte-for-byte, in stdin mode and in graded
  file mode (`/input/<id>.in` → `/output/<id>.out`, stdin closed,
  output mode 0644, identical bytes across two runs).
- Every X < 100,000 checked against a brute-force divisor sieve:
  0 mismatches.
- 1,119 randomised cases — uniform 62-bit draws, near-top values,
  balanced semiprimes, prime powers, p²q, squared semiprimes, smooth
  numbers, Carmichael relatives — checked against an independently
  written reference factoriser (trial division to 10^6, Floyd rho,
  12-prime Miller-Rabin): 0 mismatches.
- Pinned known values: primes 2^62 − 57 and 2^61 − 1; powers 2^61 and
  3^39; squares 999999937², (2^31 − 1)², 1009⁴; primorials; Carmichael
  numbers 561, 1105, 1729, 41041; the kit's pseudoprimes and its
  rho-trap 2789 × 1277.

## Files

- `main.py` — the complete entry (standard library only), executed as
  `python3 -P -s main.py`. In graded runs it reads the sole
  `/input/<id>.in` and writes `/output/<id>.out`; with no graded input
  present it uses stdin/stdout, which is how the local harness drives
  the same code path.
- `LICENSE` — MIT.

## License

MIT — see `LICENSE`.
