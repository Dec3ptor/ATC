"""Demo 1 -- the classical paradigm: index calculus for the DLP in F_p^*.

Run:  python3 -m demos.demo_fp_dlog
"""
import random

from ic.index_calculus_fp import index_calculus_dlog, multiplicative_order


def main():
    rng = random.Random(1234)
    p = 100003           # p-1 = 2 * 50001 = 2 * 3 * 7 * 2381 (squarefree)
    g = next(x for x in range(2, p) if multiplicative_order(x, p) == p - 1)
    x_true = rng.randrange(2, p - 1)
    h = pow(g, x_true, p)

    print("=" * 68)
    print("Index calculus for the discrete log in F_p^*")
    print("=" * 68)
    print(f"prime p           = {p}")
    print(f"primitive root g  = {g}   (order {p-1})")
    print(f"secret x          = {x_true}")
    print(f"target h = g^x    = {h}")
    print("-" * 68)
    print("Collecting relations  g^e = (product of small primes) ...")
    x, stats = index_calculus_dlog(p, g, h, bound=80, rng=rng, verbose=True)
    print("-" * 68)
    print(f"recovered x       = {x}")
    print(f"check g^x == h    : {pow(g, x, p) == h}")
    print(f"matches secret    : {x == x_true % (p - 1)}")
    print(f"stats             : {stats}")
    print()
    print("The three moves -- factor base, relation collection, exponent")
    print("linear algebra -- are exactly what the elliptic-curve version reuses.")


if __name__ == "__main__":
    main()
