"""Demo 2 -- Semaev summation polynomials and their defining property.

Run:  python3 -m demos.demo_semaev
"""
import random

import sympy as sp

from ic.ff import FiniteField
from ic.ec import EllipticCurve
from ic.semaev import summation_poly, eval_semaev, _X


def main():
    rng = random.Random(7)
    print("=" * 68)
    print("Semaev summation polynomials  S_m(x_1, ..., x_m)")
    print("=" * 68)
    print("Defining property:  S_m(x_1..x_m) = 0  <=>  there are points")
    print("P_i = (x_i, y_i) on E with  P_1 + ... + P_m = O.\n")

    X1, X2, X3 = _X(1), _X(2), _X(3)
    print("S_2 =", sp.expand(summation_poly(2)))
    print("S_3 =", sp.collect(sp.expand(summation_poly(3)), X3))
    for m in range(2, 5):
        gens = [_X(i) for i in range(1, m + 1)]
        P = sp.Poly(summation_poly(m), *gens)
        print(f"  S_{m}: degree {2**(m-2)} in each variable, {len(P.terms())} terms")

    print("-" * 68)
    print("Empirical check over F_1009 on  y^2 = x^3 + x + 1 :")
    p = 1009
    E = EllipticCurve(FiniteField(p), 1, 1)
    xi = lambda P: P.x.c[0]
    for m in range(2, 5):
        vanish = 0
        trials = 0
        for _ in range(50):
            pts = [E.random_point(rng) for _ in range(m - 1)]
            s = E.O
            for P in pts:
                s = s + P
            last = -s
            if last.is_identity():
                continue
            pts.append(last)
            if any(P.is_identity() for P in pts):
                continue
            trials += 1
            vanish += eval_semaev(m, [xi(P) for P in pts], 1, 1, p) == 0
        nz = sum(
            eval_semaev(m, [xi(E.random_point(rng)) for _ in range(m)], 1, 1, p) != 0
            for _ in range(50)
        )
        print(
            f"  S_{m}: vanishes on {vanish}/{trials} summing-to-O tuples; "
            f"nonzero on {nz}/50 random tuples"
        )
    print("-" * 68)
    print("So Semaev turns 'these points sum to zero' into a single polynomial")
    print("equation in the x-coordinates -- the hook an index calculus needs.")


if __name__ == "__main__":
    main()
