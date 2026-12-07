"""Full elliptic-curve index calculus over an extension field F_{q^n}.

Puts the pieces together exactly like the classical F_p^* algorithm:

    factor base  ->  relation collection  ->  exponent linear algebra  ->  log

with the Gaudry-Diem factor base (x in F_q) and Semaev/Weil decomposition
(decomp.py) supplying the relations.

We arrange the curve so E(F_{q^n}) is cyclic of squarefree order N with a known
generator P; then every point is a multiple of P, the discrete logs

    l_i = log_P(B_i)      (B_i the factor-base points)

are well-defined mod N, and each decomposition

    [alpha]P + [beta]Q = B_{i_1} + ... + B_{i_n}

gives a linear relation   alpha + beta*k = sum_i n_i * l_i   (mod N),
where k = log_P(Q) is what we want.  Collect > |factor base| relations, solve
the linear system mod N (CRT across the distinct primes of N), read off k.
"""
from __future__ import annotations

import random

from .ec import EllipticCurve, Point, point_order, bsgs, _factor
from .decomp import Decomposer
from .index_calculus_fp import k_mod_prime, _crt, _factor_int


def _is_squarefree(n: int) -> bool:
    return all(e == 1 for e in _factor(n).values())


def _solve_for_k(rows, rhs, t, N, P, Q, cofactor_bound=200000):
    """Recover k = log_P(Q) from the collected relations.

    The relations determine the unknown vector (l_1..l_t, k) only modulo the
    subgroup that the factor base generates.  We therefore:
      * solve the exponent system prime-by-prime, keeping each prime l | N at
        which the system has full rank  ->  gives k mod M,
      * clean up the remaining cofactor c = N / M with baby-step/giant-step
        (the factor base simply misses those primes; the cofactor is small).

    Returns (k, M, cofactor) on success, or None if nothing was determined yet
    or the cofactor is still too large to finish.
    """
    determined, residues = [], []
    for l in _factor_int(N):  # squarefree N -> distinct primes
        kl = k_mod_prime(rows, rhs, t + 1, t, l)  # unknown #t is k
        if kl is not None:
            determined.append(l)
            residues.append(kl)
    if not determined:
        return None
    M = 1
    for l in determined:
        M *= l
    a = _crt(residues, determined) if len(determined) > 1 else residues[0] % M
    c = N // M
    if c == 1:
        return a % N, M, c
    if c > cofactor_bound:
        return None  # determined part too small; gather more relations first
    # k = a + M*j, 0 <= j < c  ->  solve j on the order-c subgroup
    Pp = M * P            # has order c
    Qp = Q - a * P        # equals j * Pp
    j = bsgs(Pp, Qp, c)
    if j is None:
        return None
    return (a + M * j) % N, M, c


def find_cyclic_curve(F, rng: random.Random, squarefree: bool = True, tries: int = 400):
    """Search for (E over F_q, N, P) with E(F_{q^n}) cyclic of order N.

    Curve coefficients a, b are taken in the base field F_q (as the
    decomposition engine requires).  Returns (E, N, P) with P a generator.
    """
    p = F.p
    for _ in range(tries):
        a, b = rng.randrange(p), rng.randrange(p)
        try:
            E = EllipticCurve(F, a, b)
        except ValueError:
            continue  # singular
        N = E.order()
        if squarefree and not _is_squarefree(N):
            continue
        # look for a generator (proves cyclicity when found)
        P = None
        for _ in range(40):
            cand = E.random_point(rng)
            if point_order(cand, N) == N:
                P = cand
                break
        if P is not None:
            return E, N, P
    raise RuntimeError("no suitable cyclic curve found; adjust parameters")


def ecdlp_index_calculus(
    E: EllipticCurve,
    N: int,
    P: Point,
    Q: Point,
    rng: random.Random | None = None,
    verbose: bool = False,
):
    """Return k with Q = [k]P, found by index calculus.  Also returns stats."""
    rng = rng or random.Random()
    D = Decomposer(E, verbose=verbose)
    t = len(D.factor_base)

    rows, rhs = [], []
    seen = set()
    decomp_success = 0
    decomp_attempts = 0
    k = M = cof = None
    needed = t + 6
    while True:
        while len(rows) < needed:
            alpha = rng.randrange(1, N)
            beta = rng.randrange(1, N)
            if (alpha, beta) in seen:
                continue
            seen.add((alpha, beta))
            R = alpha * P + beta * Q
            decomp_attempts += 1
            if verbose and decomp_attempts % 50 == 0:
                print(
                    f"    attempts={decomp_attempts} relations={len(rows)}/{needed}",
                    flush=True,
                )
            dec = D.decompose(R)
            if dec is None:
                continue
            decomp_success += 1
            row = D.relation_vector(dec)  # length t
            row = row + [(-beta) % N]      # coefficient of the unknown k
            rows.append(row)
            rhs.append(alpha % N)
            if decomp_attempts > 200000:
                raise RuntimeError("relation collection stalled")
        got = _solve_for_k(rows, rhs, t, N, P, Q)
        if got is not None:
            k, M, cof = got
            if k * P == Q:
                break
        # not enough rank yet (or cofactor still too big): collect more
        needed += max(4, t // 3)
        if needed > 60 * t + 200:
            raise RuntimeError("could not determine k; raise field/base size")

    stats = {
        "field": repr(E.F),
        "group_order": N,
        "factor_base_size": t,
        "relations_used": len(rows),
        "decomp_attempts": decomp_attempts,
        "decomp_success": decomp_success,
        "decomp_rate": round(decomp_success / max(1, decomp_attempts), 3),
        "determined_modulus": M,     # k pinned down mod M by linear algebra
        "cofactor_bsgs": cof,        # small leftover cleaned up by BSGS
    }
    return k, stats
