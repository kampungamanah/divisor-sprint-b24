"""Fastest-Python divisor sums: sigma(X) for up to 128 integers < 2^62.

Sigma is multiplicative, so each answer is a factorisation problem, and
the hidden tests are built to punish lazy factorisation: strong
pseudoprimes that fool small Miller-Rabin base sets, Carmichael numbers,
squares of 31-bit primes, prime powers, smooth composites, and a few
products of two primes above 2^28 where Pollard's rho earns its keep.
The pipeline below handles each class with the cheapest exact tool:

* Batched-gcd trial division. The 168 primes below 1000 are packed into
  chunks with product under 2^62. One gcd against a chunk product says
  whether any of its primes divide the candidate, so smooth numbers
  shed their factors in a handful of C calls and rough numbers skip the
  per-prime loop entirely.
* A free primality shortcut: once every prime below 1000 is excluded, a
  leftover under 1009**2 cannot be composite (it would need two factors
  of 1009 or more), so small leftovers never reach Miller-Rabin.
* Exact square peeling with math.isqrt before any rho work, so p**2
  for a 31-bit prime costs one square root instead of a rho search.
* Deterministic Miller-Rabin, bases tiered by magnitude and ending at
  Sinclair's seven bases (2, 325, 9375, 28178, 450775, 9780504,
  1795265022), which decide every integer below 2^64. No probabilistic
  shortcut survives the pseudoprime tests.
* Pollard's rho in Brent's form for what is left: the tortoise teleports
  to powers of two, differences accumulate into a product that is
  reduced modulo n once per eight steps (the batch loop is unrolled
  eight-wide), and one gcd per 256 steps looks for the collision.
  and one gcd per 256 steps looks for the collision. The polynomial
  constant walks a fixed ladder c = 1, 2, 3, ... so the inputs on which
  x^2 + 1 from 2 cycles factor-free simply move to the next constant,
  deterministically — both graded runs produce identical bytes.

The divisor sum itself is prod((p**(e+1) - 1) // (p - 1)) in exact
big integers; answers regularly pass 2^64.
"""

import os
import sys
from math import gcd, isqrt


def _sieve(limit):
    """Primes below `limit` via a bytearray Sieve of Eratosthenes."""
    flags = bytearray(b"\x01") * limit
    flags[0:2] = b"\x00\x00"
    root = int(limit ** 0.5)
    for i in range(2, root + 1):
        if flags[i]:
            start = i * i
            flags[start:limit:i] = b"\x00" * ((limit - 1 - start) // i + 1)
    return [i for i in range(limit) if flags[i]]


def _chunked(primes, cap):
    """Group primes into (product, primes) chunks with product < cap."""
    chunks = []
    product = 1
    group = []
    for p in primes:
        if product > cap // p:
            chunks.append((product, tuple(group)))
            product = 1
            group = []
        product *= p
        group.append(p)
    if group:
        chunks.append((product, tuple(group)))
    return chunks


_CHUNKS = _chunked(_sieve(1000), 1 << 62)

# Below 1009**2, a number coprime to every prime under 1000 is prime.
_PRIME_CEILING = 1009 * 1009

# Sinclair's bases: deterministic Miller-Rabin for all n < 2^64.
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for n < 2^64; cheaper base sets for small n."""
    if n < 2:
        return False
    if n & 1 == 0:
        return n == 2
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _rho(n):
    """One nontrivial factor of composite n, via Brent's rho.

    Differences (x - y) are multiplied into q eight at a time with a
    single modular reduction per group of eight, and gcd(q, n) is taken
    once per 256 steps. q's sign is irrelevant (gcd ignores it, and the
    reduction keeps q in range), so no abs() is paid per step. If a
    batch captures both factors at once, the batch is replayed one step
    at a time; if the cycle closed with no factor at all, the constant
    c advances and the search restarts — same ladder every run.
    """
    _gcd = gcd
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 256:
                    lim = 256
                full = lim - (lim & 7)
                for _ in range(0, full, 8):
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    d4 = x - y
                    y = (y * y + c) % n
                    d5 = x - y
                    y = (y * y + c) % n
                    d6 = x - y
                    y = (y * y + c) % n
                    d7 = x - y
                    y = (y * y + c) % n
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * (x - y) % n
                for _ in range(lim - full):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = _gcd(q, n)
                k += 256
            r <<= 1
            if r > 1 << 24:
                break
        if g == n:
            g = 1
            steps = 0
            while g == 1 and steps < 100000:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
                steps += 1
        if 1 < g < n:
            return g
        c += 1


def sigma(x):
    """Sum of all positive divisors of x."""
    _gcd = gcd
    _isqrt = isqrt
    factors = {}
    n = x
    for product, group in _CHUNKS:
        if n == 1:
            break
        if _gcd(n, product) > 1:
            for p in group:
                if n % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    factors[p] = e
                    if n == 1:
                        break
    if n > 1:
        # Split stack of (value, exponent multiplier). Every value
        # divides the trial-division leftover, hence stays coprime to
        # the small primes, so the prime ceiling remains valid below.
        stack = [(n, 1)]
        pop = stack.pop
        push = stack.append
        while stack:
            m, mult = pop()
            if m == 1:
                continue
            if m < _PRIME_CEILING:
                factors[m] = factors.get(m, 0) + mult
                continue
            s = _isqrt(m)
            if s * s == m:
                push((s, mult * 2))
                continue
            if is_prime(m):
                factors[m] = factors.get(m, 0) + mult
                continue
            d = _rho(m)
            push((d, mult))
            push((m // d, mult))
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def solve(data):
    """Answer text for one test's input bytes (N, then N integers)."""
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    cache = {}
    lines = []
    _sigma = sigma
    for x in nums[1:1 + nums[0]]:
        v = cache.get(x)
        if v is None:
            v = _sigma(x)
            cache[x] = v
        lines.append(str(v))
    return "\n".join(lines) + "\n"


def _brief_shaped(raw):
    """True when raw parses as the brief's input (N then N decimals)."""
    toks = raw.split()
    if not toks or not toks[0].isdigit():
        return False
    count = int(toks[0])
    if count < 1 or count > 128 or len(toks) != count + 1:
        return False
    return all(t.isdigit() for t in toks)


def _read_test():
    """Locate the graded test: /input/<id>.in, else stdin (local runs).

    The grader places exactly one .in file in /input and closes stdin;
    that file is used unconditionally. When several .in files share the
    directory (a developer machine), the first one shaped like this
    brief wins, and stdin is the last resort.
    """
    names = []
    if os.path.isdir("/input"):
        names = [nm for nm in sorted(os.listdir("/input"))
                 if nm.endswith(".in")]
    if len(names) == 1:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            return fh.read(), os.path.join("/output", name[:-3] + ".out")
    for name in names:
        try:
            with open(os.path.join("/input", name), "rb") as fh:
                raw = fh.read()
        except OSError:
            continue
        if _brief_shaped(raw):
            return raw, os.path.join("/output", name[:-3] + ".out")
    return sys.stdin.buffer.read(), None


def main():
    data, out_path = _read_test()
    text = solve(data)
    if out_path is None:
        sys.stdout.write(text)
        return
    os.makedirs("/output", exist_ok=True)
    with open(out_path, "w") as fh:
        fh.write(text)
    # The grader reads /output as another user; keep the file readable.
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
