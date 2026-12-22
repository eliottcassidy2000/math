# A two-parameter Mersenne dyadic obstruction using an odd ideal power

22 December 2026. Extends [Riemann's Mersenne unit argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797945244666249) beyond the fixed skew coefficient 8. The essential step is using two different principal powers of the same labeled prime: the odd exponent comes from the Mersenne coefficient, not from the leading dyadic scale.

**Theorem.** Let a=2^r with r≥3, and b=2^m−1 with m odd and m≥2r−1. There are no integers t≡0 mod 8 and L≥0 such that
```
t³+a*t²+b*t−a = 2^L.
```
In particular for every integer s≥1, the cubic a²s³+a²s²+bs−1 is not a power of 2. This excludes the positive-axis proper-divisor candidate in the balanced affine Vieta chart with T and u multiples of a. It does not exclude negative basins, does not force arbitrary Fermat divisors into the balanced chart for r>3, and does not determine the Fermat-prime count.

Let f(X)=X³+aX²+bX−a. Since b>a²/3, its derivative is positive everywhere on the real line. It has a unique real zero θ in (0,1). The polynomial is monic and has no integer zero, so it is irreducible and its field has signature (1,1).

At 2 there are three distinct degree-one roots: the even root P by ordinary Hensel, and roots Q,R congruent to 1,−1 mod 8 by the strong Hensel criterion at ±1, where f(±1)=±2^m and v₂(f'(±1))=1. Then (θ)=P^r and (θ+a)=P^(m+r). Indeed their positive norms are respectively a and a(b+1); at the two odd roots both elements are units. Define
```
gamma = (theta+a)/theta = 2^m/(1-theta²),
U = theta^m/gamma^r.
```
The second expression for gamma is the cubic equation itself. We have (gamma)=P^m, and gamma is 1 mod 8 at both Q and R. Thus U is a positive global unit, with residues (1,−1) at Q,R. It is nonsquare, so by Dirichlet rank one it is an odd power of a generator of the positive units. All odd 2-adic square classes modulo 8 have exponent 2. Consequently **every** positive unit is 1 modulo 8 at Q.

If f(t)=2^L with t divisible by 8, then (t−θ)=P^L and t−θ>0 in the real embedding. Hence (t−θ)^m/gamma^L is a positive unit, but at Q its residue is (−1)^m=−1. Contradiction. Substituting t=a*s and dividing f(t) by a gives the stated cubic. In particular the argument also covers **even r**, where clearing the marked support by merely raising to the r-th power would lose the sign.

For the balanced Vieta interpretation, with D(T)=T⁴+aT³+bT²−aT+1 and q=1+Tu, the invariant I=(T²+u²+aT+au+b)/(1+Tu) gives x²+y²−Ixy+x+y=(I−b)/a² for T=a*x,u=a*y. When the right side is positive the same affine descent and Lucas factorization as in [Weil's original proof](https://github.com/eliottcassidy2000/math/blob/b1ff4848a5801823267634e59564c674212067c6/research/weil-fermat-skew-quartic-affine-vieta-dyadic-rigidity.md) apply without changing any inequalities: I=b+a²s(s+1)≥69. The whole-quartic branch is excluded for dyadic T since D(T) is a multiple of 3 exceeding 3; the only possible proper branch needs Is−1=a²s³+a²s²+bs−1 dyadic, just excluded.

Three remote archive mechanisms: [fixed-zero additive-order strata](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/01-canon/theorems/THM-3408-fixed-zero-additive-order-duality-and-six-core-corridor.md) retain the order of a named quotient rather than only its size; [shared-row reciprocal minors](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/research/principal-unit-reciprocal-shared-row-bank-exact-law.md) show that two probes must share the same underlying row; [harmonic jet pair balance](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/05-knowledge/results/harmonic_jet_conductor_deepest_poles_pair_balance_20261210.md) explains why equal totals are weaker than cancellation at the same marked place. Here the odd power P^m both clears the exact ideal and preserves its marked unit sign.
