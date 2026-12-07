"""Demo 4 -- WHY prime-field curves (secp256k1, P-256) resist index calculus.

The Gaudry-Diem attack needs a PROPER SUBFIELD F_q inside F_{q^n} for two
things:

  (a) a small factor base  -- "points whose x lies in F_q" -- which is only
      a ~N^{1/n} fraction of the group, and
  (b) Weil restriction     -- rewriting one Semaev equation over F_{q^n} as n
      lower-degree equations over F_q, so a decomposition can actually be
      solved.

Over a PRIME field F_p there is no proper subfield.  n = 1, so:
  (a) the only "subfield factor base" is the whole group -- zero compression;
  (b) there is nothing to restrict to -- Semaev's equation stays a single
      high-degree equation over F_p, no easier than the problem you started
      with.

That is the wall.  For ECDLP over a prime field the best published algorithm
is still generic: Pollard rho / BSGS at O(sqrt(N)).  Whether a prime-field
index calculus exists is a famous OPEN problem.  A genuine classical break of
P-256 / secp256k1 would be a solution to it.

Run:  python3 -m demos.demo_prime_field_barrier
"""
import math
import random
import time

from ic.ff import extension_field, FiniteField
from ic.ec import EllipticCurve, bsgs


def factor_base_size(E, q):
    """# points of E whose x-coordinate lies in the base field F_q."""
    F = E.F
    count = 0
    for a in range(q):
        count += len(E.lift_x(F([a])))
    return count


def compression_table():
    print("=" * 72)
    print("(a) Factor-base compression needs a proper subfield")
    print("=" * 72)
    print("Gaudry-Diem factor base = { P in E(F_q^n) : x(P) in F_q }.")
    print()
    print(f"{'field':>10} {'group N':>10} {'|factor base|':>14} "
          f"{'compression':>12}")
    print("-" * 72)
    q = 5
    rng = random.Random(0)
    for n in range(1, 4):
        if n == 1:
            F = FiniteField(q)
        else:
            F = extension_field(q, n, rng)
        # a fixed nonsingular curve defined over F_q
        a, b = 2, 1
        E = EllipticCurve(F, a, b)
        N = E.order()
        fb = factor_base_size(E, q)
        comp = N / fb
        label = f"F_{q}" if n == 1 else f"F_{q}^{n}"
        note = "  <- prime field: NO compression" if n == 1 else ""
        print(f"{label:>10} {N:>10} {fb:>14} {comp:>11.1f}x{note}")
    print("-" * 72)
    print("As n grows the group grows like q^n but the factor base stays ~q,")
    print("so compression ~ q^(n-1).  At n = 1 (a prime field) it is 1.")
    print()


def degree_barrier():
    print("=" * 72)
    print("(b) The Semaev-equation degree barrier")
    print("=" * 72)
    print("To write R as a sum of m points you solve S_{m+1}=0, and")
    print("S_{m+1} has degree 2^(m-1) in each variable:")
    print()
    print(f"   {'m (summands)':>14} {'deg per var':>12}")
    for m in range(1, 7):
        print(f"   {m:>14} {2**(m-1):>12}")
    print()
    print("Over F_q^n, Weil restriction splits that ONE equation over F_q^n")
    print("into n equations over F_q, each of bounded degree -- solvable for")
    print("fixed small n.  Over a prime field there is no such split: you are")
    print("left with a single equation of exponential degree.  No decomposition,")
    print("no relations, no index calculus.")
    print()


def generic_scaling():
    print("=" * 72)
    print("(c) What is actually left over a prime field: generic sqrt(N)")
    print("=" * 72)
    rng = random.Random(1)
    print(f"{'prime p':>12} {'~bits':>6} {'Hasse bound N<=':>16} "
          f"{'BSGS steps ~2sqrt(N)':>22} {'solved':>7}")
    print("-" * 72)
    for p in [1009, 10007, 100003, 1000003, 10000019]:
        Fp = FiniteField(p)
        # pick a nonsingular curve and a real DLP instance
        while True:
            a, b = rng.randrange(p), rng.randrange(p)
            try:
                E = EllipticCurve(Fp, a, b)
                break
            except ValueError:
                continue
        # Hasse: #E in [p+1-2sqrt(p), p+1+2sqrt(p)]; this upper bound >= ord(G)
        bound = p + 1 + 2 * math.isqrt(p) + 1
        G = E.random_point(rng)
        k = rng.randrange(2, p)          # some exponent < ord(G) bound
        Q = k * G
        steps = 2 * (int(math.isqrt(bound)) + 1)
        t0 = time.time()
        rec = bsgs(G, Q, bound)
        solved = rec is not None and rec * G == Q
        print(f"{p:>12} {p.bit_length():>6} {bound:>16} {steps:>22,} "
              f"{str(solved):>7}  [{time.time()-t0:.2f}s]")
    print("-" * 72)
    print("BSGS / Pollard rho cost ~ sqrt(N).  Extrapolating to a 256-bit")
    print("group:  sqrt(2^256) = 2^128 operations -- infeasible.")
    print()
    print("secp256k1 (Bitcoin) and P-256 are prime-field curves.  No published")
    print("algorithm beats this sqrt(N) wall for them.  THAT is the open door")
    print("a real classical break -- the thing rumored behind the NSA advisory --")
    print("would have to walk through.")


def main():
    compression_table()
    degree_barrier()
    generic_scaling()


if __name__ == "__main__":
    main()
