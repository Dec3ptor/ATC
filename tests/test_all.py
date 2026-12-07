"""Self-checking test suite.  Run:  python3 -m tests.test_all"""
import random

from ic.ff import FiniteField, extension_field, is_irreducible, sqrt_mod
from ic.ec import EllipticCurve, bsgs, point_order
from ic.semaev import summation_poly, eval_semaev, _X
from ic.index_calculus_fp import index_calculus_dlog, multiplicative_order
from ic.ecdlp_ic import find_cyclic_curve, ecdlp_index_calculus

import sympy as sp

PASS = 0
FAIL = 0


def check(name, cond):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  ok   {name}")
    else:
        FAIL += 1
        print(f"  FAIL {name}")


def test_fields():
    rng = random.Random(1)
    Fp = FiniteField(101)
    a, b = Fp(7), Fp(55)
    check("Fp inverse", a * a.inverse() == Fp(1))
    check("Fp fermat", a ** 100 == Fp(1))

    for p, n in [(5, 2), (7, 3), (11, 2), (13, 4)]:
        F = extension_field(p, n, rng)
        check(f"irreducible modulus F_{p}^{n}", is_irreducible(list(F.modulus), p))
        x = F.random(rng)
        while x.is_zero():
            x = F.random(rng)
        check(f"ext inverse F_{p}^{n}", x * x.inverse() == F.one())
        check(f"ext fermat F_{p}^{n}", x ** (F.card - 1) == F.one())
        check(f"Frobenius<->base F_{p}^{n}",
              all((e ** p == e) == e.in_base_field()
                  for e in (F.random(rng) for _ in range(20))))

    p = 10007
    check("sqrt_mod correct",
          all((lambda r: r is None or (r * r) % p == v)(sqrt_mod(v, p))
              for v in (rng.randrange(p) for _ in range(50))))


def test_curve():
    rng = random.Random(2)
    F = extension_field(7, 3, rng)
    E = EllipticCurve(F, 2, 3)
    P, Q, R = (E.random_point(rng) for _ in range(3))
    check("identity", (P + (-P)).is_identity())
    check("double", 2 * P == P + P)
    check("assoc", (P + Q) + R == P + (Q + R))
    check("commut", P + Q == Q + P)
    check("scalar", 5 * P == P + P + P + P + P)

    Fp = FiniteField(1009)
    E2 = EllipticCurve(Fp, 3, 8)
    N = E2.order()
    G = E2.random_point(rng)
    k = rng.randrange(2, N)
    rec = bsgs(G, k * G, N)
    check("bsgs", rec is not None and rec * G == k * G)


def test_semaev():
    rng = random.Random(3)
    for m in range(2, 5):
        gens = [_X(i) for i in range(1, m + 1)]
        deg = sp.degree(sp.Poly(summation_poly(m), gens[0]), gens[0])
        check(f"S_{m} degree 2^{m-2}", deg == 2 ** (m - 2))

    p = 1009
    E = EllipticCurve(FiniteField(p), 1, 1)
    xi = lambda P: P.x.c[0]
    for m in range(2, 5):
        all_vanish = True
        for _ in range(25):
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
            if eval_semaev(m, [xi(P) for P in pts], 1, 1, p) != 0:
                all_vanish = False
        check(f"S_{m} vanishes on summing tuples", all_vanish)


def test_index_calculus_fp():
    rng = random.Random(4)
    p = 10007
    g = next(x for x in range(2, p) if multiplicative_order(x, p) == p - 1)
    ok = True
    for _ in range(3):
        x_true = rng.randrange(2, p - 1)
        x, _ = index_calculus_dlog(p, g, pow(g, x_true, p), bound=60, rng=rng)
        ok = ok and pow(g, x, p) == pow(g, x_true, p)
    check("index calculus F_p^*", ok)


def test_ec_index_calculus():
    rng = random.Random(2024)
    F = extension_field(11, 2, rng)
    E, N, P = find_cyclic_curve(F, rng)
    ok = True
    for _ in range(3):
        k_true = rng.randrange(2, N)
        Q = k_true * P
        k, _ = ecdlp_index_calculus(E, N, P, Q, rng)
        ok = ok and (k * P == Q)
    check("EC index calculus F_q^2", ok)


def main():
    for t in (test_fields, test_curve, test_semaev,
              test_index_calculus_fp, test_ec_index_calculus):
        print(f"[{t.__name__}]")
        t()
    print("-" * 40)
    print(f"{PASS} passed, {FAIL} failed")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
