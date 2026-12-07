"""Classical index calculus for the discrete logarithm in F_p^*.

This is the *paradigm* every index-calculus attack follows:

    1. choose a FACTOR BASE  B  (here: small primes),
    2. RELATION COLLECTION: find many   g^e = product of factor-base elements,
       each giving a linear equation   e = sum a_i * log_g(q_i)   (mod ord),
    3. LINEAR ALGEBRA over the exponents to solve for log_g(q_i),
    4. an INDIVIDUAL-LOG step to express the target over the factor base.

The elliptic-curve algorithms in this package keep steps 1-4 and change only
the meaning of "relation" (that is the whole difficulty -- see semaev.py).

To keep the exponent linear algebra clean, we solve modulo the group order by
the CRT across its *distinct prime* factors (so we require a squarefree group
order; the demos pick primes accordingly).  Real implementations handle prime
powers too, but the idea is identical.
"""
from __future__ import annotations

import random
from math import gcd


# ---------------------------------------------------------------------------
# smoothness
# ---------------------------------------------------------------------------
def primes_up_to(bound: int):
    sieve = bytearray([1]) * (bound + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(bound ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(sieve[i * i :: i]))
    return [i for i in range(2, bound + 1) if sieve[i]]


def factor_over_base(z: int, base):
    """Return exponent list if z factors completely over `base`, else None."""
    exps = [0] * len(base)
    for i, q in enumerate(base):
        while z % q == 0:
            z //= q
            exps[i] += 1
    return exps if z == 1 else None


# ---------------------------------------------------------------------------
# linear algebra modulo a squarefree n (CRT across prime factors)
# ---------------------------------------------------------------------------
def _factor_int(n: int):
    out, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def _solve_mod_prime(rows, rhs, k: int, l: int):
    """Solve an (overdetermined) linear system mod prime l for k unknowns.

    rows[i] is a length-k list, rhs[i] a scalar.  Returns a length-k solution,
    or None if the available relations do not pin down every unknown.
    """
    A = [[c % l for c in r] + [b % l] for r, b in zip(rows, rhs)]
    m = len(A)
    pivot_col = [-1] * k
    r = 0
    for c in range(k):
        # find a pivot in column c at or below row r
        piv = next((i for i in range(r, m) if A[i][c] % l != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], l - 2, l)
        A[r] = [(v * inv) % l for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] % l != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % l for j in range(k + 1)]
        pivot_col[c] = r
        r += 1
        if r == m:
            break
    if any(pc == -1 for pc in pivot_col):
        return None  # under-determined: need more relations
    return [A[pivot_col[c]][k] % l for c in range(k)]


def k_mod_prime(rows, rhs, nvars: int, kidx: int, l: int):
    """Return the value of unknown #kidx mod l, iff it is uniquely determined.

    Row-reduces the (possibly rank-deficient) system A x = b mod l.  Unlike a
    full solve, this only asks whether ONE distinguished unknown is constant
    across the whole solution set -- the usual situation in index calculus,
    where the factor-base logs l_i may stay free while the target log k is
    still pinned down.  Returns None if k is free, depends on a free variable,
    or the system is inconsistent.
    """
    A = [[c % l for c in r] + [b % l] for r, b in zip(rows, rhs)]
    m = len(A)
    pivot_of_col = [-1] * nvars
    r = 0
    for c in range(nvars):
        piv = next((i for i in range(r, m) if A[i][c] % l != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], l - 2, l)
        A[r] = [(v * inv) % l for v in A[r]]
        for i in range(m):
            if i != r and A[i][c] % l != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % l for j in range(nvars + 1)]
        pivot_of_col[c] = r
        r += 1
        if r == m:
            break
    # inconsistency check
    for i in range(m):
        if A[i][nvars] % l != 0 and all(A[i][j] % l == 0 for j in range(nvars)):
            return None
    free = [c for c in range(nvars) if pivot_of_col[c] == -1]
    if pivot_of_col[kidx] == -1:
        return None  # k itself is free
    prow = pivot_of_col[kidx]
    if any(A[prow][f] % l != 0 for f in free):
        return None  # k's value would depend on a free variable
    return A[prow][nvars] % l


def solve_mod_n(rows, rhs, k: int, n: int):
    """Solve a linear system mod squarefree n via CRT over its prime factors."""
    fac = _factor_int(n)
    if any(e > 1 for e in fac.values()):
        raise ValueError(
            f"group order {n} is not squarefree ({fac}); "
            "this teaching solver handles the squarefree case only"
        )
    sols, mods = [], []
    for l in fac:
        s = _solve_mod_prime(rows, rhs, k, l)
        if s is None:
            return None
        sols.append(s)
        mods.append(l)
    # CRT each coordinate
    out = []
    for j in range(k):
        out.append(_crt([s[j] for s in sols], mods))
    return out


def _crt(residues, moduli):
    x, m = 0, 1
    for r, mod in zip(residues, moduli):
        g, p, _ = _egcd(m, mod)
        assert g == 1
        x = (x + m * ((r - x) * p % mod)) % (m * mod)
        m *= mod
    return x % m


def _egcd(a, b):
    if b == 0:
        return a, 1, 0
    g, x, y = _egcd(b, a % b)
    return g, y, x - (a // b) * y


# ---------------------------------------------------------------------------
# the algorithm
# ---------------------------------------------------------------------------
def index_calculus_dlog(
    p: int,
    g: int,
    h: int,
    bound: int,
    order: int | None = None,
    rng: random.Random | None = None,
    verbose: bool = False,
):
    """Find x with g^x = h (mod p) by index calculus.

    `order` is the multiplicative order of g (defaults to p-1, i.e. g is a
    primitive root).  Returns (x, stats).
    """
    rng = rng or random.Random()
    n = order if order is not None else p - 1
    base = primes_up_to(bound)
    k = len(base)

    # --- step 2+3: collect relations until the system has full rank ------
    rows, rhs = [], []
    seen = set()
    tries = 0
    needed = k + 10  # start with a few spare relations
    logs = None
    while True:
        while len(rows) < needed:
            tries += 1
            e = rng.randrange(1, n)
            if e in seen:
                continue
            seen.add(e)
            z = pow(g, e, p)
            exps = factor_over_base(z, base)
            if exps is not None:
                rows.append(exps)
                rhs.append(e)
            if tries > 500000:
                raise RuntimeError("relation collection stalled; raise the bound")
        logs = solve_mod_n(rows, rhs, k, n)
        if logs is not None:
            break
        needed += max(4, k // 4)  # under-determined -> gather more and retry
        if needed > 20 * k + 40:
            raise RuntimeError("could not reach full rank; raise the bound")

    if verbose:
        print(f"  factor base: {k} primes up to {bound}")
        print(f"  collected {len(rows)} relations in {tries} trials")

    # sanity: each recovered log must satisfy g^{log} == q
    for q, lg in zip(base, logs):
        assert pow(g, lg, p) == q % p, "internal: bad factor-base log"

    # --- step 4: individual logarithm ------------------------------------
    while True:
        s = rng.randrange(1, n)
        w = (h * pow(g, s, p)) % p
        exps = factor_over_base(w, base)
        if exps is not None:
            x = (sum(a * lg for a, lg in zip(exps, logs)) - s) % n
            break

    assert pow(g, x, p) == h % p, "internal: final log is wrong"
    stats = {
        "factor_base_size": k,
        "relations": len(rows),
        "trials": tries,
        "bound": bound,
    }
    return x, stats


def multiplicative_order(g: int, p: int) -> int:
    """Order of g in F_p^* (needs the factorization of p-1; fine for toys)."""
    n = p - 1
    order = n
    for q, e in _factor_int(n).items():
        for _ in range(e):
            if pow(g, order // q, p) == 1:
                order //= q
            else:
                break
    return order
