# Index-Calculus Laboratory for the Elliptic-Curve Discrete Log

A small, self-contained, **runnable** laboratory for the mathematics behind
index-calculus attacks on the discrete logarithm — the classical case over
`F_p^*`, and the real elliptic-curve machinery (Semaev summation polynomials +
the Gaudry–Diem attack via Weil restriction) over extension fields `F_{q^n}`.

Everything here is pure Python + [sympy], runs on toy parameters you can watch,
and is checked by a test suite. The point is to *see the math work* — including
the place where it famously stops working: prime-field curves like **P-256** and
**secp256k1**.

```
pip install sympy
python3 -m tests.test_all                       # 33 checks
python3 -m demos.demo_fp_dlog                    # classical index calculus
python3 -m demos.demo_semaev                     # summation polynomials
python3 -m demos.demo_ec_index_calculus          # full ECDLP break over F_{q^2}
python3 -m demos.demo_ec_index_calculus --n3      # ... and F_{q^3} (slow)
python3 -m demos.demo_prime_field_barrier        # why P-256 / secp256k1 resist
```

---

## 1. The index-calculus paradigm

Every index-calculus algorithm has the same four moves. Fix a cyclic group `G`
of order `N` with generator `g`, and a target `h = g^x`; we want `x`.

1. **Factor base** `B = {b_1, …, b_t} ⊂ G` — a small set of "simple" elements.
2. **Relation collection** — find many random `g^{e_j}` that are *products of
   factor-base elements*, `g^{e_j} = ∏_i b_i^{a_{ji}}`. Taking `log_g`:
   `e_j ≡ Σ_i a_{ji} · log_g(b_i)  (mod N)`.
3. **Linear algebra** — once you have more than `t` relations, solve that linear
   system for the unknowns `log_g(b_i)`.
4. **Individual logarithm** — write the target over the factor base,
   `h · g^{s} = ∏_i b_i^{c_i}`, and read off `x = Σ_i c_i log_g(b_i) − s`.

Over `F_p^*` the factor base is just *the small primes*, and "is a product of
factor-base elements" means *is B-smooth*. That gives the classic
subexponential `L_p[1/2]` algorithm.

> `ic/index_calculus_fp.py` — the whole paradigm in ~150 lines.
> `demos/demo_fp_dlog.py` solves a real DLP mod a 17-bit prime.

The elliptic-curve algorithms in this repo keep moves 1–4 *unchanged*. Only one
thing is hard: on an elliptic curve there is no notion of a point being
"small", so **what is a relation?**

---

## 2. Semaev summation polynomials — the hook

For `E : y² = x³ + a·x + b`, the `m`-th **summation polynomial** `S_m` is a
polynomial in `m` variables with the defining property

```
S_m(x_1, …, x_m) = 0
   ⇔   ∃ y_1,…,y_m with P_i = (x_i, y_i) ∈ E  and  P_1 + ⋯ + P_m = O.
```

It turns the *geometric* statement "these points sum to zero" into a single
*algebraic* equation in the `x`-coordinates alone. That is the hook move 2 needs.

```
S_2(X1, X2) = X1 − X2
S_3(X1, X2, X3) = (X1−X2)² X3²
                  − 2[(X1+X2)(X1·X2 + a) + 2b] X3
                  + [(X1·X2 − a)² − 4b(X1+X2)]
S_m = Res_X( S_{m-1}(X1,…,X_{m-2}, X),  S_3(X_{m-1}, X_m, X) )
```

`S_m` has degree `2^{m-2}` in each variable — an exponential blow-up that drives
the whole method's cost.

> `ic/semaev.py` builds them by resultants and verifies the defining property:
> `demo_semaev` shows `S_m` vanishing on 50/50 summing tuples and non-vanishing
> on random ones.

---

## 3. Gaudry–Diem: index calculus on `E(F_{q^n})`

Now a factor base with real structure. Take `E` defined over the base field
`F_q`, but work in `E(F_{q^n})`. Define

```
Factor base   F = { P ∈ E(F_{q^n}) : x(P) ∈ F_q }.
```

There are only about `q` such points inside a group of size `≈ q^n` — a factor
base that is an `N^{1/n}` fraction of the group.

**Relation = decomposition.** To get one relation, pick a random
`R = [α]P + [β]Q` and try to write it as a sum of `n` factor-base points:

```
R = P_1 + ⋯ + P_n ,    all P_i ∈ F .
```

By Semaev this is exactly `S_{n+1}(x_1, …, x_n, x(R)) = 0` with every
`x_i ∈ F_q`. That is one equation over `F_{q^n}`.

**Weil restriction of scalars** turns it into something solvable. Pick an
`F_q`-basis `{1, t, …, t^{n-1}}` of `F_{q^n}`. Writing the single `F_{q^n}`
equation out coordinate-by-coordinate in that basis gives

```
n polynomial equations over F_q   in the n unknowns  x_1, …, x_n ∈ F_q .
```

For fixed small `n` this system has bounded degree and can be solved (Gröbner
basis at scale; here, transparently, by search over `F_q^n`). Each solution,
after fixing signs, is a relation. Then it is just moves 3–4 again — with one
honest wrinkle:

**The factor base must generate the group.** The exponent linear algebra only
pins down `k = log_P Q` modulo the subgroup the factor base generates. The few
missing prime factors of `N` are cleaned up by a cheap baby-step/giant-step on
the small cofactor. (You can watch `determined_modulus` and `cofactor_bsgs` in
the demo output.)

> `ic/decomp.py` — Semaev + Weil restriction (precomputed once symbolically,
> then pure numeric plug-in per point).
> `ic/ecdlp_ic.py` — the full attack. `demo_ec_index_calculus` recovers a secret
> `k` over `F_{11²}` in ~0.1 s, and over `F_{7³}` (using `S_4`, a 3-variable
> Weil system) in under a minute.

This is the setting where elliptic-curve index calculus is *known* to beat
generic attacks: as `n` grows, the compression `≈ q^{n-1}` grows with it, and
the attack becomes subexponential (Diem) — even polynomial-time for suitable
families. It is the engine behind Weil-descent / GHS attacks on curves over
binary and other extension fields, and why standards bodies avoid them.

---

## 4. The prime-field barrier — why P-256 and secp256k1 stand

Run `demo_prime_field_barrier` and the wall is explicit. The Gaudry–Diem
construction needs a **proper subfield** `F_q ⊊ F_{q^n}` for two independent
reasons:

* **(a) the small factor base** "`x ∈ F_q`" is only an `N^{1/n}` slice of the
  group;
* **(b) the Weil restriction** that splits one high-degree equation into `n`
  solvable ones.

A **prime field `F_p` has no proper subfield.** So `n = 1`, and:

* **(a) collapses:** the only "subfield factor base" is the whole group — zero
  compression. (Demo: `F_5` shows compression `1.0×`; `F_{5²}`, `F_{5³}` show
  `3.5×`, `18.7×`.)
* **(b) collapses:** there is nothing to restrict to. Semaev's equation stays a
  *single* equation of exponential degree `2^{m-1}` over `F_p`, no easier than
  the problem you started with.

What is left over a prime field is the **generic** cost: Pollard rho / BSGS at
`O(√N)`. The demo solves real prime-field ECDLPs up to 24-bit in milliseconds
with step counts tracking `2√N`, then extrapolates:

```
√(2^256) = 2^128 operations  →  infeasible.
```

**secp256k1** (Bitcoin) and **P-256** are prime-field curves. No published
algorithm beats this `√N` wall for them. Whether a prime-field elliptic-curve
index calculus exists at all is a long-standing **open problem**.

### Connection to the December 2026 NSA advisory

The public reporting around the NSA's "accelerate your post-quantum migration"
advisory includes a *speculation* (Valsorda, and an anonymous source cited by
Schneier; disputed by others) that **256-bit elliptic curves may be weakened by
a classical attack** — i.e. no quantum computer required. If true, such an
attack would be precisely a breach of the barrier in §4: a classical,
prime-field index calculus (or some other sub-`√N` method) against curves like
P-256. As of this writing that remains unconfirmed and inferential. This lab
makes concrete *what* such a breakthrough would have to defeat — and shows the
same machinery succeeding in the one place it provably works, the extension
fields.

This is a teaching model on toy parameters. It does not threaten any real curve,
and the prime-field path here is deliberately the generic `√N` one — because
that is, as far as the open literature knows, the best there is.

---

## 5. Module map

| file | contents |
|------|----------|
| `ic/ff.py` | `F_p` and `F_{q^n}` arithmetic; Tonelli–Shanks; Rabin irreducibility |
| `ic/ec.py` | short-Weierstrass curves, group law, order, BSGS |
| `ic/semaev.py` | summation polynomials `S_m` via resultants |
| `ic/index_calculus_fp.py` | classical index calculus for `F_p^*` + exponent linear algebra |
| `ic/decomp.py` | Gaudry–Diem factor base + Semaev/Weil point decomposition |
| `ic/ecdlp_ic.py` | full elliptic-curve index calculus over `F_{q^n}` |
| `demos/` | four narrated demos |
| `tests/test_all.py` | 33 self-checks |

### Further reading

- I. Semaev, *Summation polynomials and the discrete logarithm problem on
  elliptic curves* (2004).
- P. Gaudry, *Index calculus for abelian varieties of small dimension and the
  elliptic curve discrete logarithm problem* (2009).
- C. Diem, *On the discrete logarithm problem in elliptic curves* (2011).
- C. Petit & J.-J. Quisquater, *On polynomial systems arising from a Weil
  descent* (2012).

[sympy]: https://www.sympy.org
