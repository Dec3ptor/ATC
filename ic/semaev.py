"""Semaev summation polynomials.

For  E: y^2 = x^3 + a*x + b, the m-th summation polynomial S_m is a symmetric
polynomial in x_1, ..., x_m with the defining property

    S_m(x_1, ..., x_m) = 0
        <=>  there exist y_1, ..., y_m with P_i = (x_i, y_i) on E
             and  P_1 + P_2 + ... + P_m = O (the identity).

So Semaev polynomials turn the *geometric* condition "these points sum to zero"
into a single *algebraic* equation in x-coordinates only.  That is precisely the
hook an index calculus needs: a relation among points becomes a polynomial
equation we can try to solve.

Construction:
    S_2(X1, X2) = X1 - X2
    S_3(X1, X2, X3) = (X1 - X2)^2 X3^2
                      - 2((X1 + X2)(X1 X2 + a) + 2b) X3
                      + ((X1 X2 - a)^2 - 4b(X1 + X2))
    S_m(X1,...,Xm)  = Res_X( S_{m-1}(X1,...,X_{m-2}, X), S_3(X_{m-1}, X_m, X) )

S_m has degree 2^{m-2} in each variable -- the exponential blow-up that governs
the whole method's cost.
"""
from __future__ import annotations

import functools

import sympy as sp

a_sym, b_sym = sp.symbols("a b")


def _X(i: int):
    return sp.Symbol(f"X{i}")


def S2():
    return _X(1) - _X(2)


def S3():
    X1, X2, X3 = _X(1), _X(2), _X(3)
    return (
        (X1 - X2) ** 2 * X3 ** 2
        - 2 * ((X1 + X2) * (X1 * X2 + a_sym) + 2 * b_sym) * X3
        + ((X1 * X2 - a_sym) ** 2 - 4 * b_sym * (X1 + X2))
    )


def _s3_in(u, v, w):
    """S3 with its three variables substituted by expressions u, v, w."""
    X1, X2, X3 = _X(1), _X(2), _X(3)
    return S3().subs({X1: u, X2: v, X3: w}, simultaneous=True)


@functools.lru_cache(maxsize=None)
def summation_poly(m: int):
    """Return S_m as a sympy expression in X1..Xm, a, b (expanded)."""
    if m < 2:
        raise ValueError("m must be >= 2")
    if m == 2:
        return sp.expand(S2())
    if m == 3:
        return sp.expand(S3())
    # S_m = Res_X( S_{m-1}(X1..X_{m-2}, X), S3(X_{m-1}, X_m, X) )
    X = sp.Symbol("Xres")
    prev = summation_poly(m - 1)
    # substitute the last variable of S_{m-1} by X
    prev_sub = prev.subs(_X(m - 1), X)
    s3 = _s3_in(_X(m - 1), _X(m), X)
    res = sp.resultant(sp.Poly(prev_sub, X), sp.Poly(s3, X))
    return sp.expand(sp.sympify(res))


@functools.lru_cache(maxsize=None)
def _poly_mod_full(m: int, a: int, b: int, p: int):
    """S_m over GF(p) with a, b substituted, as a Poly in X1..Xm (cached)."""
    gens = [_X(i) for i in range(1, m + 1)]
    expr = summation_poly(m).subs({a_sym: a % p, b_sym: b % p})
    return sp.Poly(expr, *gens, modulus=p)


def eval_semaev(m: int, xs, a, b, p: int) -> int:
    """Evaluate S_m at concrete x-coordinates and curve params, reduced mod p.

    `xs` is a list of m integers (x-coordinates as elements of F_p).  Uses the
    compiled GF(p) Poly and substitutes one generator at a time, which is far
    faster than symbolic subs into the raw expression.
    """
    poly = _poly_mod_full(m, a % p, b % p, p)
    for g, v in zip(poly.gens, xs):
        poly = poly.eval(g, int(v) % p)
    return int(poly) % p


def semaev_as_poly_mod(m: int, a: int, b: int, p: int, gens):
    """Return S_m as a sympy Poly over GF(p), with a,b substituted.

    `gens` is the list of generator symbols (subset / renaming of X1..Xm) the
    caller wants; by default pass [X(1), ..., X(m)].
    """
    expr = summation_poly(m).subs({a_sym: a % p, b_sym: b % p})
    return sp.Poly(expr, *gens, modulus=p)
