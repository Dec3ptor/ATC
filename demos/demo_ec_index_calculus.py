"""Demo 3 -- full elliptic-curve index calculus over an extension field.

This is the Gaudry-Diem attack: factor base = points with x-coordinate in the
base field F_q, relations from Semaev + Weil restriction, then exponent linear
algebra.  It solves the ECDLP in E(F_{q^n}) faster than generic methods when n
grows -- the setting where index calculus on elliptic curves is KNOWN to work.

Run:  python3 -m demos.demo_ec_index_calculus            # F_{q^2}, fast
      python3 -m demos.demo_ec_index_calculus --n3       # also F_{q^3}, slow
"""
import random
import sys
import time

from ic.ff import extension_field
from ic.ecdlp_ic import find_cyclic_curve, ecdlp_index_calculus


def run(q, n, seed):
    rng = random.Random(seed)
    F = extension_field(q, n, rng)
    E, N, P = find_cyclic_curve(F, rng)
    k_true = rng.randrange(2, N)
    Q = k_true * P

    print("=" * 68)
    print(f"EC index calculus over {F}   (|field| = {q**n})")
    print("=" * 68)
    print(f"curve        : {E}")
    print(f"group order  : {N}  (cyclic)")
    print(f"generator P  : {P}")
    print(f"secret k     : {k_true}")
    print(f"target Q=kP  : {Q}")
    print("-" * 68)
    t0 = time.time()
    k, stats = ecdlp_index_calculus(E, N, P, Q, rng, verbose=True)
    dt = time.time() - t0
    print("-" * 68)
    print(f"recovered k  : {k}")
    print(f"[k]P == Q    : {k * P == Q}")
    print(f"matches secret: {k == k_true % N}")
    print(f"factor base  : {stats['factor_base_size']} points "
          f"(group has {N}; compression ~{N / stats['factor_base_size']:.0f}x)")
    print(f"relations    : {stats['relations_used']} "
          f"(from {stats['decomp_attempts']} decomposition attempts, "
          f"rate {stats['decomp_rate']})")
    print(f"k pinned mod  : {stats['determined_modulus']}  "
          f"(linear algebra); cofactor {stats['cofactor_bsgs']} via BSGS")
    print(f"time         : {dt:.1f}s")
    print()


def main():
    run(q=11, n=2, seed=2024)
    if "--n3" in sys.argv:
        run(q=7, n=3, seed=99)


if __name__ == "__main__":
    main()
