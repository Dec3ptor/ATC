"""Finite field arithmetic: prime fields F_p and extension fields F_{p^n}.

Elements are represented uniformly as a tuple of ``n`` coefficients over F_p
(little-endian: index ``i`` is the coefficient of ``t^i``), where ``t`` is a
root of the chosen monic irreducible modulus polynomial.  A prime field is just
the case ``n == 1``.

This is written for clarity and correctness on *toy* parameters, not speed.
It is deliberately self-contained (no sympy) so the field layer can be reasoned
about on its own.
"""
from __future__ import annotations

import random


# ---------------------------------------------------------------------------
# modular integer helpers
# ---------------------------------------------------------------------------
def egcd(a: int, b: int):
    """Extended Euclid: returns (g, x, y) with a*x + b*y = g = gcd(a, b)."""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    return old_r, old_s, old_t


def inv_mod(a: int, p: int) -> int:
    a %= p
    if a == 0:
        raise ZeroDivisionError("inverse of 0")
    g, x, _ = egcd(a, p)
    if g != 1:
        raise ZeroDivisionError(f"{a} is not invertible mod {p}")
    return x % p


def sqrt_mod(a: int, p: int):
    """Square root of a modulo an odd prime p (Tonelli-Shanks), or None.

    O(polylog p): used so prime-field curves need no O(p) square-root table.
    """
    a %= p
    if a == 0:
        return 0
    if p == 2:
        return a
    if pow(a, (p - 1) // 2, p) != 1:
        return None  # non-residue
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # write p-1 = q * 2^s with q odd
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    # find a non-residue z
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = (t2 * t2) % p
            i += 1
            if i == m:
                return None
        b = pow(c, 1 << (m - i - 1), p)
        m, c = i, (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


# ---------------------------------------------------------------------------
# field element
# ---------------------------------------------------------------------------
class FFElement:
    """An element of a :class:`FiniteField`, stored as a coefficient tuple."""

    __slots__ = ("c", "F")

    def __init__(self, coeffs, F: "FiniteField"):
        p, n = F.p, F.n
        c = [x % p for x in coeffs]
        if len(c) < n:
            c = c + [0] * (n - len(c))
        elif len(c) > n:
            raise ValueError("too many coefficients for this field")
        self.c = tuple(c)
        self.F = F

    # -- helpers -----------------------------------------------------------
    def _check(self, other):
        if other.F is not self.F:
            raise TypeError("operands live in different fields")

    def is_zero(self) -> bool:
        return all(x == 0 for x in self.c)

    def in_base_field(self) -> bool:
        """True iff this element actually lies in the prime subfield F_p."""
        return all(x == 0 for x in self.c[1:])

    # -- arithmetic --------------------------------------------------------
    def __add__(self, o):
        self._check(o)
        p = self.F.p
        return FFElement([(a + b) % p for a, b in zip(self.c, o.c)], self.F)

    def __sub__(self, o):
        self._check(o)
        p = self.F.p
        return FFElement([(a - b) % p for a, b in zip(self.c, o.c)], self.F)

    def __neg__(self):
        p = self.F.p
        return FFElement([(-a) % p for a in self.c], self.F)

    def __mul__(self, o):
        p = self.F.p
        if isinstance(o, int):
            return FFElement([(a * o) % p for a in self.c], self.F)
        self._check(o)
        if self.F.n == 1:
            return FFElement([(self.c[0] * o.c[0]) % p], self.F)
        # schoolbook polynomial multiply then reduce mod the modulus
        prod = [0] * (2 * self.F.n - 1)
        for i, a in enumerate(self.c):
            if a == 0:
                continue
            for j, b in enumerate(o.c):
                if b:
                    prod[i + j] = (prod[i + j] + a * b) % p
        return FFElement(self.F._reduce(prod), self.F)

    __rmul__ = __mul__

    def __pow__(self, e: int):
        if e < 0:
            return self.inverse() ** (-e)
        result = self.F.one()
        base = self
        while e:
            if e & 1:
                result = result * base
            base = base * base
            e >>= 1
        return result

    def inverse(self):
        if self.is_zero():
            raise ZeroDivisionError("inverse of 0")
        if self.F.n == 1:
            return FFElement([inv_mod(self.c[0], self.F.p)], self.F)
        # Fermat: a^(q^n - 2) for nonzero a in F_{q^n}
        return self ** (self.F.card - 2)

    def __truediv__(self, o):
        return self * o.inverse()

    # -- dunder ------------------------------------------------------------
    def __eq__(self, o):
        return isinstance(o, FFElement) and o.F is self.F and o.c == self.c

    def __hash__(self):
        return hash((id(self.F), self.c))

    def __repr__(self):
        if self.F.n == 1:
            return f"{self.c[0]}"
        terms = []
        for i, a in enumerate(self.c):
            if a == 0:
                continue
            if i == 0:
                terms.append(f"{a}")
            elif i == 1:
                terms.append(f"{a}*t" if a != 1 else "t")
            else:
                terms.append(f"{a}*t^{i}" if a != 1 else f"t^{i}")
        return " + ".join(terms) if terms else "0"


# ---------------------------------------------------------------------------
# field
# ---------------------------------------------------------------------------
class FiniteField:
    """F_p when ``modulus is None``; otherwise F_{p^n} = F_p[t]/(modulus)."""

    def __init__(self, p: int, modulus=None):
        self.p = p
        if modulus is None:
            self.n = 1
            self.modulus = (0, 1)
        else:
            m = [c % p for c in modulus]
            while len(m) > 1 and m[-1] == 0:
                m.pop()
            if m[-1] != 1:
                raise ValueError("modulus must be monic")
            self.n = len(m) - 1
            self.modulus = tuple(m)
        self.card = p ** self.n

    # -- constructors ------------------------------------------------------
    def __call__(self, val) -> FFElement:
        if isinstance(val, FFElement):
            if val.F is self:
                return val
            raise TypeError("element from a different field")
        if isinstance(val, int):
            return FFElement([val], self)
        return FFElement(list(val), self)

    def zero(self) -> FFElement:
        return FFElement([0], self)

    def one(self) -> FFElement:
        return FFElement([1], self)

    def gen(self) -> FFElement:
        """A generator of the field as an algebra: the root ``t`` (or 1 if prime)."""
        return FFElement([0, 1] if self.n > 1 else [1], self)

    # -- internals ---------------------------------------------------------
    def _reduce(self, coeffs):
        """Reduce a polynomial (list of coeffs) mod the modulus, in place-ish."""
        p, n = self.p, self.n
        mod = self.modulus  # degree n, monic
        a = [x % p for x in coeffs]
        for i in range(len(a) - 1, n - 1, -1):
            coef = a[i]
            if coef:
                # subtract coef * t^(i-n) * modulus
                for j in range(n + 1):
                    a[i - n + j] = (a[i - n + j] - coef * mod[j]) % p
        return a[:n]

    # -- enumeration / sampling -------------------------------------------
    def elements(self):
        """Iterate over all field elements (only sane for tiny fields)."""
        p, n = self.p, self.n
        idx = [0] * n
        for _ in range(self.card):
            yield FFElement(list(idx), self)
            # increment mixed-radix counter
            k = 0
            while k < n:
                idx[k] += 1
                if idx[k] < p:
                    break
                idx[k] = 0
                k += 1

    def base_elements(self):
        """Iterate over the prime subfield F_p embedded in this field."""
        for a in range(self.p):
            yield FFElement([a], self)

    def random(self, rng: random.Random | None = None) -> FFElement:
        rng = rng or random
        return FFElement([rng.randrange(self.p) for _ in range(self.n)], self)

    def sqrt_table(self):
        """Cached map  (square's coeff tuple) -> list of its square roots."""
        tab = getattr(self, "_sqrt_tab", None)
        if tab is None:
            tab = {}
            for y in self.elements():
                key = (y * y).c
                tab.setdefault(key, []).append(y)
            self._sqrt_tab = tab
        return tab

    def __repr__(self):
        if self.n == 1:
            return f"F_{self.p}"
        return f"F_{self.p}^{self.n}"


# ---------------------------------------------------------------------------
# irreducible polynomial search (Rabin's test)
# ---------------------------------------------------------------------------
def _poly_mulmod(a, b, mod, p):
    """Multiply two polynomials (coeff lists) modulo ``mod`` over F_p."""
    deg = len(mod) - 1
    prod = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    prod[i + j] = (prod[i + j] + x * y) % p
    # reduce mod `mod`
    for i in range(len(prod) - 1, deg - 1, -1):
        c = prod[i]
        if c:
            for j in range(deg + 1):
                prod[i - deg + j] = (prod[i - deg + j] - c * mod[j]) % p
    return _trim(prod[:deg], p)


def _trim(a, p):
    a = [x % p for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def _poly_powmod(base, e, mod, p):
    result = [1]
    while e:
        if e & 1:
            result = _poly_mulmod(result, base, mod, p)
        base = _poly_mulmod(base, base, mod, p)
        e >>= 1
    return result


def _poly_gcd(a, b, p):
    a, b = _trim(a[:], p), _trim(b[:], p)
    while not (len(b) == 1 and b[0] == 0):
        # a mod b
        a = _poly_divmod_rem(a, b, p)
        a, b = b, a
    a = _trim(a, p)
    # normalize to monic so a unit gcd is exactly [1]
    if not (len(a) == 1 and a[0] == 0):
        lead_inv = inv_mod(a[-1], p)
        a = [(c * lead_inv) % p for c in a]
    return a


def _poly_divmod_rem(a, b, p):
    a = _trim(a[:], p)
    b = _trim(b[:], p)
    db = len(b) - 1
    inv_lead = inv_mod(b[-1], p)
    while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
        da = len(a) - 1
        coef = (a[-1] * inv_lead) % p
        shift = da - db
        for j in range(len(b)):
            a[shift + j] = (a[shift + j] - coef * b[j]) % p
        a = _trim(a, p)
        if da == 0:
            break
    return _trim(a, p)


def is_irreducible(poly, p: int) -> bool:
    """Rabin irreducibility test for a monic polynomial over F_p."""
    poly = _trim(poly[:], p)
    n = len(poly) - 1
    if n <= 0:
        return False
    if n == 1:
        return True
    x = [0, 1]
    # x^(p^n) == x  (mod poly)
    xpn = _poly_powmod(x, p ** n, poly, p)
    if _trim([(xpn[i] if i < len(xpn) else 0) - (x[i] if i < len(x) else 0)
              for i in range(max(len(xpn), len(x)))], p) != [0]:
        return False
    # for every prime q | n: gcd(x^(p^(n/q)) - x, poly) == 1
    for q in _prime_divisors(n):
        xpnq = _poly_powmod(x, p ** (n // q), poly, p)
        diff = _trim([(xpnq[i] if i < len(xpnq) else 0) - (x[i] if i < len(x) else 0)
                      for i in range(max(len(xpnq), len(x)))], p)
        if _poly_gcd(diff, poly, p) != [1]:
            return False
    return True


def _prime_divisors(n: int):
    out, d = set(), 2
    while d * d <= n:
        while n % d == 0:
            out.add(d)
            n //= d
        d += 1
    if n > 1:
        out.add(n)
    return out


def find_irreducible(p: int, n: int, rng: random.Random | None = None):
    """Return coefficients of a monic irreducible polynomial of degree n over F_p."""
    rng = rng or random
    if n == 1:
        return [0, 1]
    while True:
        cand = [rng.randrange(p) for _ in range(n)] + [1]
        if cand[0] == 0:
            continue  # x | poly, reducible
        if is_irreducible(cand, p):
            return cand


def extension_field(p: int, n: int, rng: random.Random | None = None) -> FiniteField:
    """Build F_{p^n} with a freshly found irreducible modulus."""
    return FiniteField(p, find_irreducible(p, n, rng))
