"""Point decomposition over the Gaudry-Diem factor base, via Weil restriction.

Setting:  E is defined over the base field F_q (so a, b in F_q) but considered
over the extension F_{q^n}.  The FACTOR BASE is

    F = { P in E(F_{q^n}) : x(P) in F_q }          (about q points)

To build one relation we take a point R and try to write

    R = P_1 + P_2 + ... + P_n      with every P_i in F.

By Semaev, that is equivalent to

    S_{n+1}(x_1, ..., x_n, x(R)) = 0      with each x_i in F_q.

S_{n+1} evaluated here is a single equation over F_{q^n}.  Writing it out in a
basis {1, t, ..., t^{n-1}} of F_{q^n}/F_q -- "Weil restriction of scalars" --
splits it into n polynomial equations over F_q in the n unknowns x_1..x_n.
We precompute that split ONCE (with the coordinates of x(R) left as symbols
r_0..r_{n-1}), then every concrete R is just a numeric plug-in.

The system is solved here by direct search over F_q^n -- transparent and
obviously correct for the toy fields used in the demos.  At real sizes one
replaces this with a Groebner-basis solve; the exponential cost of that step
(S_{n+1} has degree 2^{n-1} per variable) is exactly what makes the method
subexponential for growing n and useless for prime fields (n = 1).
"""
from __future__ import annotations

import itertools

import sympy as sp

from .ec import EllipticCurve, Point
from .semaev import summation_poly, a_sym, b_sym, _X


class Decomposer:
    def __init__(self, E: EllipticCurve, verbose: bool = False):
        self.E = E
        self.F = E.F
        self.p = E.F.p
        self.n = E.F.n
        if self.n < 2:
            raise ValueError("decomposition is meaningful only over an extension field")
        # curve must be defined over the base field F_p for this construction
        if not (E.a.in_base_field() and E.b.in_base_field()):
            raise ValueError("this engine expects a, b in the base field F_q")
        a_int, b_int = E.a.c[0], E.b.c[0]
        n = self.n

        Xs = [_X(i) for i in range(1, n + 1)]
        rs = [sp.Symbol(f"r{k}") for k in range(n)]
        T = sp.Symbol("T")
        xR = sum(rs[k] * T ** k for k in range(n))

        expr = summation_poly(n + 1).subs(
            {a_sym: a_int, b_sym: b_int, _X(n + 1): xR}
        )
        expr = sp.expand(expr)

        # reduce the T-polynomial modulo the field modulus f(t):
        #   t^d  ==  (t^d reduced) expressed in the basis 1, t, ..., t^{n-1}
        tgen = self.F.gen()
        maxd = sp.Poly(expr, T).degree() if expr.has(T) else 0
        tpow = [(tgen ** d).c for d in range(maxd + 1)]  # each is a length-n vector

        comp = [sp.Integer(0) for _ in range(n)]
        for d in range(maxd + 1):
            c = expr.coeff(T, d)
            if c == 0:
                continue
            vec = tpow[d]
            for j in range(n):
                if vec[j] % self.p:
                    comp[j] += int(vec[j]) * c
        comp = [sp.expand(c) for c in comp]

        self.Xs, self.rs = Xs, rs
        self.components = comp
        self._funcs = [sp.lambdify(Xs + rs, c, modules="math") for c in comp]

        # factor base: all points with x in F_q, indexed
        self.factor_base = self._build_factor_base()
        self.index = {P: i for i, P in enumerate(self.factor_base)}
        if verbose:
            print(
                f"  decomposer over {self.F}: n={n}, "
                f"|factor base|={len(self.factor_base)}, "
                f"Weil system = {n} eqns in {n} unknowns"
            )

    # ------------------------------------------------------------------
    def _build_factor_base(self):
        pts = []
        for a in range(self.p):
            x = self.F([a])  # x in F_q embedded in F_{q^n}
            pts.extend(self.E.lift_x(x))
        return pts

    def _system_vanishes(self, xs, rvec) -> bool:
        p = self.p
        for f in self._funcs:
            if f(*xs, *rvec) % p != 0:
                return False
        return True

    # ------------------------------------------------------------------
    def decompose(self, R: Point):
        """Try to write R as a sum of n factor-base points.

        Returns a list of n Points (all in the factor base) summing to R,
        or None if R does not decompose over the factor base.
        """
        if R.is_identity():
            return None
        rvec = [int(c) for c in R.x.c]  # coords of x(R) in the basis
        p, n = self.p, self.n

        for xs in itertools.product(range(p), repeat=n):
            if not self._system_vanishes(xs, rvec):
                continue
            # candidate x-coordinates; lift and fix signs so the sum is R
            lifts = []
            ok = True
            for xi in xs:
                pl = self.E.lift_x(self.F([xi]))
                if not pl:
                    ok = False
                    break
                lifts.append(pl)
            if not ok:
                continue
            for combo in itertools.product(*lifts):
                s = self.E.O
                for P in combo:
                    s = s + P
                if s == R:
                    return list(combo)
        return None

    def relation_vector(self, points):
        """Turn a decomposition into a count vector over the factor base."""
        row = [0] * len(self.factor_base)
        for P in points:
            row[self.index[P]] += 1
        return row
