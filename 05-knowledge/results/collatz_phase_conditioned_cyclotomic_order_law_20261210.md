# Phase-conditioned order laws for fixed Collatz controllers

**PROVED**, for a fixed finite entry and repeating positive
valuation controller. This combines the archived
[commuting-word phase test](session114_continuation_symmetry_20261030/collatz/PERIODIC_CONTENT_RATES.md)
with the [all-prime order-shell law](collatz_period_end_cyclotomic_order_distribution_20261210.md).
The all-phase aggregate recovers the zeta law when it grows
quadratically, but a single marked phase can retain a different
arithmetic bias.

Write F_w=(Px+B)/Q and let x_*=-B/(P−Q) be its rational
fixed point. Take entry u, controller w, and nonempty prefix
v of w. At block k the actual affine prefix is F_v F_w^k F_u.
Its content is the gcd of its cleared multiplier difference
and its cleared translation numerator. All prime factors of
content are outside {2,3}.

- If F_u F_v(x_*)≠x_*, content at this phase is bounded
  uniformly in k by a nonzero fixed integer.
- Otherwise write w=a_word^a, v u=a_word^b for the common
  primitive word. At block k, the content is **exactly** that
  of a_word repeated n=ak+b times. Orders below refer to the
  multiplier of that primitive word.

For this resonant phase, sample (k,p) across 0<=k<N,
weighted by v_p(content) log p as before. Write j=n/ord_p.
For a fixed j, put g=gcd(j,a). If g does not divide b, its
probability is zero. Otherwise set m=a/g and solve
(j/g)c=b/g (mod m). The limiting mass at j is
```text
g/j² × sum_(d>=1, gcd(d,m) divides c) μ(d) gcd(d,m)/d² .
```
At a=1 this reduces to 6/(π²j²). The time k/N still has
limiting CDF z² and is independent of j.

## 1. Promote the phase test from one prime to all prime factors

Conjugation by F_v turns the actual prefix into F_w^k F_u F_v.
Its slope and inverse slope are units in Z_p for p outside
{2,3}; its intercept is p-integral. Thus it preserves the
identity test at every p-power outside {2,3}, and so preserves
the integer content (which has no factors 2 or 3).
Write F_u F_v=(R x+D)/S. For F_w^k F_u F_v the two cleared
coefficients are
```text
L_k = P^k R−Q^k S ,
K_k = P^k D + S B (P^k−Q^k)/(P−Q).
```
Then (P−Q)K_k−B L_k=P^k[(P−Q)D+B(S−R)].
Content is coprime to P, so it divides the fixed bracket.
The bracket vanishes exactly when F_u F_v fixes x_*.
That resonant condition gives commuting affine maps. The
archived commuting-word lemma places both valuation words on
the same primitive root, giving the asserted exact repetition
formula by the same conjugation.

## 2. Arithmetic progression on order shells

The inherited shell proof contributes φ(t) log C at order t,
with an O(log(2t)) error for the fixed primitive controller
(C its maximum numerator/denominator scale). Lifting errors
and numerator corrections sum to O(N log(2N)) as before.
At quotient j we need n=jt, so t is restricted to the
progression c mod m or there are no admissible t. For fixed m,
Möbius expansion of φ gives
```text
sum_(t≤X, t=c mod m) φ(t)
 = X²/(2m) × sum_(d≥1, gcd(d,m)|c) μ(d) gcd(d,m)/d²
   + O_m(X log(2X)).
```
Indeed write t=dv in φ(t)=t sum_(d|t) μ(d)/d; the resulting
progression for v has modulus m/gcd(d,m) whenever it exists.
Summing v in it gives the quadratic main term plus O(X/d)
for fixed m. For k<=zN one has X=azN/j+O(1), and total
log mass over all k is a N² log C/2+O(N). Dividing
gives the stated law, multiplied by z² for the time mark.
Tightness is not an assumption: for j>J_0 the order
t=n/j is O(aN/J_0), and the small-order bound from the
[endpoint law](collatz_period_end_cyclotomic_order_distribution_20261210.md),
applied to all repetitions up to aN+b, gives normalized tail
O(1/J_0)+o(1).

For example when a=2, b odd, even quotients never occur
and the odd masses are 8/(π²j²). When b is even, the odd
masses are 4/(π²j²) and the even masses are 12/(π²j²),
by separating the factor 2 in the absolutely convergent sum.
So the same unmarked primitive cycle has distinct marked laws.

## 3. Sum over phases only after keeping the marks

Let d be the primitive word length. A resonant prefix v is
at the unique phase class of lengths mod d for which the
entry u reads legally on the cycle and returns to x_*:
the phase is forced by |v|+|u|=0 mod d.
More explicitly, if one such v exists, then all other
prefixes with lengths congruent to |v| mod d reach the same
cycle point, so are resonant; conversely the commuting-word
test forces that congruence. Among the nonempty prefixes of
w their exponents b are thus a consecutive interval of a
integers, where a=length(w)/d.

As k varies and these phases are joined, n=ak+b is a single
consecutive interval up to fixed end effects. All other phases
contribute only O(N) log mass by the bounded-integer result.
Therefore, if there is at least one resonance, the unmarked
all-phase quotient law is again 6/(π²j²); if there is none,
the total log mass is O(N). This extension uses a fixed entry
and a fixed controller. It says nothing about varying-controller
transitions or convergence of positive Collatz orbits.
