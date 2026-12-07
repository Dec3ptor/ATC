"""Elliptic curves in short Weierstrass form  y^2 = x^3 + a*x + b  over a
:class:`~ic.ff.FiniteField`.

Points are either the affine pair ``(x, y)`` or the identity ``O``.  Everything
here is schoolbook and meant for toy curves where we can afford to enumerate
points or run baby-step/giant-step.
"""
from __future__ import annotations

import random

from .ff import FiniteField, FFElement


class Point:
    __slots__ = ("x", "y", "curve", "inf")

    def __init__(self, curve: "EllipticCurve", x=None, y=None, inf=False):
        self.curve = curve
        self.inf = inf
        self.x = x
        self.y = y

    def is_identity(self) -> bool:
        return self.inf

    def __eq__(self, o):
        if not isinstance(o, Point) or o.curve is not self.curve:
            return False
        if self.inf or o.inf:
            return self.inf and o.inf
        return self.x == o.x and self.y == o.y

    def __hash__(self):
        if self.inf:
            return hash(("O", id(self.curve)))
        return hash((self.x.c, self.y.c, id(self.curve)))

    def __neg__(self):
        if self.inf:
            return self
        return Point(self.curve, self.x, -self.y)

    def __add__(self, o: "Point") -> "Point":
        return self.curve.add(self, o)

    def __sub__(self, o: "Point") -> "Point":
        return self.curve.add(self, -o)

    def __rmul__(self, k: int) -> "Point":
        return self.curve.mul(k, self)

    __mul__ = __rmul__

    def __repr__(self):
        if self.inf:
            return "O"
        return f"({self.x}, {self.y})"


class EllipticCurve:
    def __init__(self, F: FiniteField, a, b):
        self.F = F
        self.a = F(a)
        self.b = F(b)
        # non-singular check: 4a^3 + 27b^2 != 0
        disc = F(4) * self.a ** 3 + F(27) * self.b ** 2
        if disc.is_zero():
            raise ValueError("singular curve (discriminant is 0)")

    # -- point construction -----------------------------------------------
    @property
    def O(self) -> Point:
        return Point(self, inf=True)

    def point(self, x, y, check=True) -> Point:
        x, y = self.F(x), self.F(y)
        if check and not self.is_on_curve(x, y):
            raise ValueError(f"({x}, {y}) is not on the curve")
        return Point(self, x, y)

    def is_on_curve(self, x: FFElement, y: FFElement) -> bool:
        return (y ** 2) == (x ** 3 + self.a * x + self.b)

    def rhs(self, x: FFElement) -> FFElement:
        """The curve's right-hand side  x^3 + a*x + b."""
        return x ** 3 + self.a * x + self.b

    # -- group law ---------------------------------------------------------
    def add(self, P: Point, Q: Point) -> Point:
        if P.inf:
            return Q
        if Q.inf:
            return P
        if P.x == Q.x and (P.y + Q.y).is_zero():
            return self.O
        if P == Q:
            # doubling
            num = self.F(3) * P.x ** 2 + self.a
            den = self.F(2) * P.y
            m = num / den
        else:
            m = (Q.y - P.y) / (Q.x - P.x)
        xr = m ** 2 - P.x - Q.x
        yr = m * (P.x - xr) - P.y
        return Point(self, xr, yr)

    def mul(self, k: int, P: Point) -> Point:
        if k < 0:
            return self.mul(-k, -P)
        R = self.O
        addend = P
        while k:
            if k & 1:
                R = self.add(R, addend)
            addend = self.add(addend, addend)
            k >>= 1
        return R

    # -- points over the field --------------------------------------------
    def points(self):
        """Enumerate all affine points plus O (only for tiny fields)."""
        yield self.O
        for x in self.F.elements():
            r = self.rhs(x)
            for y in self.F.elements():
                if (y ** 2) == r:
                    yield Point(self, x, y)

    def lift_x(self, x: FFElement):
        """Return the (up to two) points with the given x-coordinate."""
        r = self.rhs(x)
        return [Point(self, x, y) for y in self.F.sqrt_table().get(r.c, [])]

    def order(self) -> int:
        """Group order via the field's square-root table (tiny fields only)."""
        total = 1  # the identity O
        for x in self.F.elements():
            total += len(self.F.sqrt_table().get(self.rhs(x).c, []))
        return total

    def random_point(self, rng: random.Random | None = None) -> Point:
        rng = rng or random
        # fast table-free path for prime fields (works for large p too)
        if self.F.n == 1:
            from .ff import sqrt_mod

            p = self.F.p
            a0, b0 = self.a.c[0], self.b.c[0]
            while True:
                xv = rng.randrange(p)
                r = (xv * xv % p * xv + a0 * xv + b0) % p
                y = sqrt_mod(r, p)
                if y is not None:
                    if y and rng.random() < 0.5:
                        y = p - y
                    return self.point(xv, y, check=False)
        while True:
            x = self.F.random(rng)
            pts = self.lift_x(x)
            if pts:
                return rng.choice(pts)

    def __repr__(self):
        return f"y^2 = x^3 + {self.a}*x + {self.b}  over {self.F}"


# ---------------------------------------------------------------------------
# discrete-log utilities (reference / verification)
# ---------------------------------------------------------------------------
def point_order(P: Point, group_order: int) -> int:
    """Order of P as a divisor of the known group order."""
    n = group_order
    order = n
    # reduce by each prime factor as far as possible
    f = _factor(n)
    for q, e in f.items():
        for _ in range(e):
            if (order // q) * P == P.curve.O and order % q == 0:
                order //= q
            else:
                break
    return order


def bsgs(P: Point, Q: Point, bound: int):
    """Baby-step giant-step: find k with k*P == Q, 0 <= k < bound, or None."""
    import math

    m = int(math.isqrt(bound)) + 1
    table = {}
    cur = P.curve.O
    for j in range(m):
        table[cur] = j
        cur = cur + P
    mP = (-(m)) * P  # -m*P
    gamma = Q
    for i in range(m + 1):
        if gamma in table:
            return i * m + table[gamma]
        gamma = gamma + mP
    return None


def _factor(n: int):
    out, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out
