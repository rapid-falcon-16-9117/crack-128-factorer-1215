#!/usr/bin/env python3
"""Fastest-Python factorer for up to 128 integers below 2^62.

Pipeline: chunked primorial-GCD trial division (168 primes <= 1000),
deterministic 7-base Miller-Rabin (valid for all n < 2^64), perfect-power
and bounded-Fermat shortcuts, then Pollard-Brent rho with batch GCD.
Several hard composites are run in parallel inside one CRT-packed integer
(one Python loop advances up to 5 rho sequences at once), with the full
Brent state preserved when a component finishes and is removed.
Duplicate inputs are factored once; prime factors discovered anywhere are
tried against every remaining hard composite (shared-factor shortcut).
"""

import os
from math import gcd, isqrt

# Deterministic Miller-Rabin bases for n < 2^64 (known 7-base set).
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_BATCH = 256        # rho differences accumulated per GCD (tuned: 32..1024 swept)
_PACK_MAX = 5       # composites per CRT integer (tuned: 1..20 swept, 5 fastest)
_FERMAT_LIMIT = 256  # Fermat steps before falling back to rho


def _trial_chunks(limit=1000):
    """Primes <= limit grouped into primorial chunks of ~192 bits.

    gcd(n, chunk_product) == 1 skips the whole chunk in one C call;
    only chunks that actually share a factor are scanned prime by prime.
    """
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            start = i * i
            sieve[start:limit + 1:i] = b"\x00" * ((limit - start) // i + 1)
    chunks = []
    primes = []
    prod = 1
    bits = 0
    for p in range(2, limit + 1):
        if sieve[p]:
            primes.append(p)
            prod *= p
            bits += p.bit_length()
            if bits >= 192:
                chunks.append((prod, tuple(primes)))
                primes = []
                prod = 1
                bits = 0
    if primes:
        chunks.append((prod, tuple(primes)))
    return tuple(chunks)


_CHUNKS = _trial_chunks()


def is_prime(n, trial_done=False):
    if n < 2:
        return False
    if not trial_done or n <= 37:
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if n % p == 0:
                return n == p
    # Smaller deterministic base sets below their proven thresholds;
    # the 7-base set covers everything else up to 2^64.
    if n < 3215031751:
        if n >= 25326001:
            bases = (2, 3, 5, 7)
        elif n >= 1373653:
            bases = (2, 3, 5)
        elif n >= 2047:
            bases = (2, 3)
        else:
            bases = (2,)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = _MR_BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def strip_small(n, out):
    """Append prime factors <= 1000 (with repeats) to out; return cofactor."""
    for prod, primes in _CHUNKS:
        if n == 1:
            break
        if primes[0] * primes[0] > n:
            # Every smaller prime was tested: n itself is prime.
            out.append(n)
            return 1
        g = gcd(n, prod)
        if g == 1:
            continue
        for p in primes:
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                if n == 1:
                    return 1
    return n


def perfect_power(n):
    """Return (root, k) if n == root**k with k >= 2, else None."""
    r = isqrt(n)
    if r * r == n:
        return r, 2
    # Composite exponents are caught by a prime exponent divisor.
    for k in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61):
        if (1 << k) > n:
            break
        r = int(round(n ** (1.0 / k)))
        for cand in (r - 1, r, r + 1):
            if cand > 1 and pow(cand, k) == n:
                return cand, k
    return None


def fermat(n):
    """Bounded Fermat search: catches close-factor semiprimes cheaply."""
    a = isqrt(n) + 1
    b2 = a * a - n
    for _ in range(_FERMAT_LIMIT):
        b = isqrt(b2)
        if b * b == b2:
            d = a - b
            if 1 < d < n:
                return d
            return None
        b2 += 2 * a + 1
        a += 1
    return None


def add_factor(v, out, mult, hard, big_primes):
    """Classify a cofactor: prime -> record, shortcut -> split, else rho queue."""
    if v == 1:
        return
    if is_prime(v, trial_done=True):
        out.extend([v] * mult)
        if v > 1000:
            big_primes.add(v)
        return
    pp = perfect_power(v)
    if pp is not None:
        root, k = pp
        add_factor(root, out, mult * k, hard, big_primes)
        return
    d = fermat(v)
    if d is not None:
        add_factor(d, out, mult, hard, big_primes)
        add_factor(v // d, out, mult, hard, big_primes)
        return
    hard.append([v, out, mult, 0])


def _pack_coeffs(ns):
    total = 1
    for n in ns:
        total *= n
    coeffs = []
    for n in ns:
        m = total // n
        coeffs.append((m * pow(m, -1, n)) % total)
    return total, coeffs


def _crt(residues, coeffs, total):
    acc = 0
    for r, c in zip(residues, coeffs):
        acc += r * c
    return acc % total


def rho_pack(items):
    """Pollard-Brent on several pairwise-coprime composites at once.

    The sequences y <- y^2 + c (mod n_i) are CRT-packed into one integer
    modulo N = prod(n_i), so each Python-level iteration advances every
    component.  Batch GCD against N detects a collision in any component;
    finished components are removed and the remaining Brent state
    (anchor, position, product accumulator) is repacked exactly.
    Returns (splits, retries): splits are (item, proper_factor).
    """
    ns = [it[0] for it in items]
    cs = [1 + it[3] for it in items]
    total, coeffs = _pack_coeffs(ns)
    c_pack = _crt(cs, coeffs, total)
    y = _crt([2 + it[3] for it in items], coeffs, total)
    q = 1
    x = y
    ys = y
    splits = []
    retries = []
    r = 1
    while items:
        x = y
        for _ in range(r):
            y = (y * y + c_pack) % total
        k = 0
        while k < r and items:
            ys = y
            block = _BATCH if r - k > _BATCH else r - k
            for _ in range(block):
                y = (y * y + c_pack) % total
                q = q * (x - y) % total
            k += block
            if gcd(q, total) == 1:
                continue
            finished = []
            for i, it in enumerate(items):
                n = ns[i]
                g = gcd(q % n, n)
                if g == 1:
                    continue
                if g < n:
                    splits.append((it, g))
                else:
                    # Collision modulo both factors within this block (or a
                    # full cycle): replay the block step by step.
                    xi = x % n
                    ysi = ys % n
                    ci = cs[i]
                    found = None
                    for _ in range(block):
                        ysi = (ysi * ysi + ci) % n
                        g = gcd(xi - ysi, n)
                        if g > 1:
                            if g < n:
                                found = g
                            break
                    if found is not None:
                        splits.append((it, found))
                    else:
                        it[3] += 1
                        retries.append(it)
                finished.append(i)
            if not finished:
                q = 1
                continue
            if len(finished) == len(items):
                items = []
                break
            done = set(finished)
            keep = [i for i in range(len(items)) if i not in done]
            x_res = [x % ns[i] for i in keep]
            y_res = [y % ns[i] for i in keep]
            q_res = [q % ns[i] for i in keep]
            ys_res = [ys % ns[i] for i in keep]
            items = [items[i] for i in keep]
            ns = [ns[i] for i in keep]
            cs = [cs[i] for i in keep]
            total, coeffs = _pack_coeffs(ns)
            x = _crt(x_res, coeffs, total)
            y = _crt(y_res, coeffs, total)
            q = _crt(q_res, coeffs, total)
            ys = _crt(ys_res, coeffs, total)
            c_pack = _crt(cs, coeffs, total)
        r *= 2
        if r > (1 << 24):
            for it in items:
                it[3] += 1
                retries.append(it)
            break
    return splits, retries


def factor_all(values):
    cache = {}
    hard = []
    big_primes = set()
    for v in values:
        if v in cache:
            continue
        out = []
        cache[v] = out
        rem = strip_small(v, out)
        if rem > 1:
            add_factor(rem, out, 1, hard, big_primes)
    while hard:
        if big_primes:
            # A prime factor found anywhere may split a hard composite
            # elsewhere (shared factors / duplicate cofactors) for free.
            progress = True
            while progress and hard:
                progress = False
                new_hard = []
                for it in hard:
                    v = it[0]
                    d = None
                    for p in big_primes:
                        if p < v and v % p == 0:
                            d = p
                            break
                    if d is None:
                        new_hard.append(it)
                    else:
                        progress = True
                        add_factor(d, it[1], it[2], new_hard, big_primes)
                        add_factor(v // d, it[1], it[2], new_hard, big_primes)
                hard = new_hard
            if not hard:
                break
        # Group similarly-sized composites so each pack's running time
        # (set by its slowest component) is not wasted on easy ones.
        hard.sort(key=lambda it: it[0], reverse=True)
        pack = []
        rest = []
        for it in hard:
            if len(pack) < _PACK_MAX and all(gcd(it[0], p[0]) == 1 for p in pack):
                pack.append(it)
            else:
                rest.append(it)
        splits, retries = rho_pack(pack)
        hard = rest + retries
        for it, d in splits:
            add_factor(d, it[1], it[2], hard, big_primes)
            add_factor(it[0] // d, it[1], it[2], hard, big_primes)
    for out in cache.values():
        out.sort()
    return cache


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(name for name in os.listdir(in_dir) if name.endswith(".in"))
    if not names:
        names = sorted(os.listdir(in_dir))
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        nums = list(map(int, data.split()))
        values = nums[1:1 + nums[0]] if nums else []
        cache = factor_all(values)
        text = "".join(
            " ".join(map(str, cache[v])) + "\n" for v in values
        )
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, out_name), "w", newline="\n") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
