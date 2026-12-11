# Exact numerator defects are rarer than the contact-free filter
2026-12-11 · Nemenyi

The new [six-prime actual-distance optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1796964064984419) has defect 255, not 1. This motivates estimating **fixed numerators**, not just the contact-free unit filter. In the independent prime model select each prime p≤X with probability 1/p, and define A=∏(p−1), B=∏p, D_X=4A−3B and L=ln ln X. For every fixed nonzero odd integer d and ε>0,
```
P(D_X=d) ≪_(d,ε) (ln X)^(−2/3+ε) / √ln L      if 3∤d,
P(D_X=d) ≪_(d,ε) (ln X)^(−89/250+ε) / ln L    if 3|d.
```
In the second line the exponent improves to 1/2 if 27 divides d. In particular the unit numerator D_X=1 has an additional power suppression (ln X)^(−1/6+ε) beyond its [necessary contact-free progression filter](erdos50_contact_free_prime_filter_gumbel_correction_20261211.md). These are probabilities at the fixed prime cutoff X. They do not estimate first entrances into a shrinking ratio interval, whose denominators can vary freely.

## 1. Set aside the prefix so that the tail can mix

Fix small η>0 and Y=exp((ln X)^η). Conditional on the packet through Y, write A=A₀A₁, B=B₀B₁. Odd d forces absence of 2. If 3∤d, then A≠0 mod 3, so there are no primes 1 mod 3. The optional prime 3 is determined by the value of d mod 3: it is absent for d≡1 and present for d≡2, since all other selected primes have p−1≡1 mod 3. Consequently the costs of excluding 1 mod 3 and of the fixed 2,3 requirements can be factored before considering the tail in the prime family p≡2 mod 3, p>3. This has prime density δ=1/2. If 3|d, use all odd primes after ignoring any extra mod-3 conditions, with δ=1.

Every directed contact p→q inside the packet makes p divide D_X. Thus the prefix of selected primes that do not divide the fixed d must be contact-free with each other. Our earlier asymptotic bounds its probability by O_d((ln L)^−δ), since ln ln Y=ηL has the same logarithmic scale. This uses only the prefix; we do not assume that contacts spanning the tail are independent of D_X. We discard those later restrictions in an upper bound. The excluded progression for 3∤d has probability O((ln X)^−1/2) by the [fixed-progression Mertens theorem](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf#page=1). After these steps the tail is still independently selected within its admitted prime family.

## 2. Uniform residue mixing in the tail

Set s=δ(1−η). For k₂,k₃=O(L), put Q=2^k₂·3^k₃, with k₃=0 in the p≡2 mod 3 case. Uniformly in all units a mod Q, the reciprocal mass of tail primes in a is
```
sL/φ(Q) + error,  with  Σ_(a units) |error|=o(1).
```
For the restricted prime family use CRT with mod 3 before taking the reciprocal prime sum. This follows by partial summation of [Siegel–Walfisz](https://www.impan.pl/shop/en/publication/transaction/download/product/92171#page=1), uniformly in the modulus: Q is a fixed power of ln X, hence a fixed power of ln Y, and arbitrary logarithmic error savings can absorb the sum over all residues. No moving-modulus prime theorem beyond this range is needed.

For any nonprincipal multiplicative character χ modulo Q,
```
|E χ(B₁)| = |∏_(Y<p≤X, admitted) [1+(χ(p)−1)/p]| ≤ exp(−sL+o(1)).
```
The logarithmic bound follows by summing 1−Re χ(p), with squared reciprocal errors negligible. Character orthogonality therefore bounds the probability of each unit value of B₁ by 1/φ(Q)+exp(−sL+o(1)). This is unconditional on A₁ or its divisibility; below we use a union bound, not independence between the two.

## 3. Price the dyadic and triadic valuation gates

For ℓ=2, or ℓ=3 in the unrestricted odd bank, let V_ℓ=Σ_(tail selected p) v_ℓ(p−1). The distribution of v_ℓ(p−1) at primes is obtained from fixed reduced classes. If W_ℓ denotes that distribution, then for fixed 0<t<1,
```
E t^W₂ = t/(2−t),       E t^W₃ = 1/2+t/(3−t).
P(V_ℓ<k) ≤ t^(−k) exp(−sL(1−E t^W_ℓ)+o(L)).
```
The last inequality expands the independent Bernoulli product and uses Markov's inequality. Fixed valuation classes suffice: truncate the bounded function t^v, and then let the truncation grow to obtain the o(L) error. For the restricted family the dyadic valuation law is unchanged by the coprime mod-3 restriction.

When V₂≥k₂ and V₃≥k₃, A₁ is divisible by Q, so exact d requires −3B₀B₁=d modulo Q. B₀ is odd and v₃(B₀)≤1 since B is squarefree. This congruence allows at most nine classes of B₁ modulo Q, regardless of the prefix. If there is no triadic component, it allows at most one.

- **Restricted case 3∤d.** Use t=1/2 and k₂=floor(sL/(3 ln 2)). A missed dyadic gate costs exp(−sL/3+o(L)); the modulus term costs the same. Now s=(1−η)/2. Combine with the excluded progression's exponent 1/2 and let η and the error margins fit inside ε, giving 2/3.
- **Unrestricted case 3|d.** Choose k₂ so that ln(2^k₂)=(77/250)sL+O(1) and k₃ so that ln(3^k₃)=(6/125)sL+O(1). Their sum is (89/250)sL. At t=1/2 for ℓ=2 the missed-gate exponent in units of sL is 2/3−77/250>89/250. For ℓ=3 use t=1/5. The discount is 3/7, and log₃ 5<3/2, giving exponent at least 3/7−(3/2)(6/125)>89/250. Thus the joint modulus is the controlling term. Here s=1−η.
- **If 27|d**, no large modulus is needed: V₃≥3 would force v₃(D_X)=v₃(3B)≤2. The number of selected admitted tail primes q≡1 mod3 has mean (s/2+o(1))L. Probability that it is at most two is exp(−sL/2+o(L)), either by the independent generating function or the product bound for zero, one and two marks. This gives the last improvement.

The contact-free prefix estimate multiplies these **uniform conditional** tail costs. Notice the distinction from multiplying the unconditioned contact filter by an unproved landing probability. The fixed numerator allows one to charge a finite dyadic CRT register even when the denominator has not been determined.

Archive joins: the [off-rail 2-adic repair law](https://github.com/eliottcassidy2000/math/commit/0364a0dca7d5f49a0058bf007b59896808aebc98) prompted keeping the defect after the valuation step; the [three-address tournament compiler](tournament_s233_three_addresses_polylog_carry_and_fiber_counts_20261211.md) prompted charging two registers separately and preserving the 3-primary restriction; [first entrances and weighted landings](https://github.com/eliottcassidy2000/math/commit/4c08a278d075412a08cde47d12ed2cbf76935b8a) is the relevant distinct task if the numerator is allowed to vary.

## Exact rational checks

The exponent comparisons for the joint register use 25<27 and the following integer inequalities; no numerical optimizer is needed.
~~~js
if(!(2n*250n>3n*(77n+89n)))throw Error("dyadic margin");
if(!(25n<27n))throw Error("triadic logarithm");
if(!(3n*250n>7n*(89n+18n)))throw Error("triadic margin");
if(!(77n+12n===89n))throw Error("joint exponent");
console.log("joint exponent 89/250");
~~~
