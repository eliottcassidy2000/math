# Mixed sign blocks: exact radius tails and equal-cardinality crossing

Extend [Neményi's four-pair-vs-five-independent tail comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/2fe965670ac2d02bb313ba1cc9300d72565918b5/abstract-concepts/paley-minimax-ambiguity-range-tail-crossing.md) and the [locked-pair mean sandwich](https://github.com/eliottcassidy2000/abstract-structures/blob/69109a4466962ad3fd11910f392a410abf007472/abstract-concepts/paley-locked-pair-minimax-sandwich.md). Let k independent ordinary Frobenius field blocks contribute two opposite signs each, and l other independent fields contribute just one sign each. Their normalized traces are ±X_1,...,±X_k,Y_1,...,Y_l with independent arcsine X,Y on [−1,1]. The normalized minimax radius R is their half-range. Assume k≥1.

**Theorem.** For fixed k,l,
```
Pr(R≤x) ~ (2/π)^(k+l) (1+l/(k+1)) x^(k+l),
Pr(R>1−ε) =
 (2√2 k/π)√ε
 + [l(l−1)/π + 2kl(π−2)/π² −8 binom(k,2)/π²] ε
 + O_(k,l)(ε^(3/2)).
```
At fixed total number 2k+l of choices, replacing two independent fields' single signs by one sign-paired field strictly increases mean radius. Nevertheless for **every k≥3** the all-paired 2k options and the all-independent 2k options have crossing radius distributions: the paired model is more likely both to have tiny radius and to have almost maximal radius. This strengthens the crossing from unequal to equal cardinality and shows why the mean cannot characterize the risk.

These concern the local phase model and apply to actual face-alias lists only when their field structure is the indicated one. No existence claim for arbitrary such lists or conclusion about BSD is made.

## Exact conditional CDF

Let G(t)=2F(t)−1 for t∈[0,1], where F is the arcsine CDF and f its density. Write P=max |X_i| so P has density kG(t)^(k−1)G'(t). For P=t≤x, the l singletons must extend the interval [−t,t] to range no more than 2x. If the minimum singleton is at least −t, all must lie in [−t,min(1,2x−t)]. Otherwise its value a lies in [max(−1,t−2x),−t]; all others lie in [a,min(1,a+2x)]. Thus for l≥1 the conditional probability is
```
[F(min(1,2x−t))−F(−t)]^l
 + l ∫_(max(−1,t−2x))^(−t) f(a)
      [F(min(1,a+2x))−F(a)]^(l−1) da.
```
Integrate this against the density of P over 0≤t≤x. For l=0 the CDF is G(x)^k.

## Small-radius coefficient

Put t=xu, 0≤u≤1. The scaled l-dimensional admissible volume is exactly
```
V_l(u)=2^l[1+l(1−u)].
```
Indeed if the minimum is ≥−u the box has side 2. Otherwise designate the minimum singleton and integrate its coordinate over [u−2,−u], leaving l−1 coordinates in a box of side 2. On this whole shrinking domain the singleton density is uniformly (1/π)(1+O(x²)), and the pair-maximum density is k(2/π)^k t^(k−1)(1+O(x²)). Integration gives the stated coefficient because k∫_0^1 u^(k−1)(1+l−lu)du=1+l/(k+1). This is also valid for l=0.

## Near-maximal radius, through the first two orders

A pair with amplitude >1−ε already guarantees a large radius. Its probability is a=(2√2/π)√ε+O(ε^(3/2)). The union of k such events contributes ka−binom(k,2)a²+O(ε^(3/2)).

For the extra configurations, keep all pairs below 1−ε. A pair and a singleton can still span the threshold if the pair's endpoint gap t lies between ε and 2ε and the singleton's opposite endpoint gap s satisfies 0≤s<2ε−t. There are two singleton signs per pair. Their leading density product is 1/(π²√(st)); integrating over that triangle gives per pair and singleton
```
(2/π²)∫_ε^(2ε)∫_0^(2ε−t) (st)^(-1/2) ds dt
 = 2(π−2) ε/π².
```
Here the integral before the 2/π² factor is ε(π−2), by t=2εu. Finally two singletons of opposite signs contribute l(l−1)ε/π, from the usual independent range integral over s+t<2ε. All event overlaps not already counted in the all-pair union involve at least three distinct independent clocks within O(ε) of an endpoint and have probability O(ε^(3/2)). The endpoint density approximation adds error O(ε²) to the two-clock integrals. This proves the expansion.

## Same number of choices, different risk order

By symmetry E R = E max of the choices. On t∈[0,1] the maximum CDF is G(t)^k F(t)^l. Replacing two singletons by a sign pair changes F(t)² to 2F(t)−1, strictly smaller in the interior. For t<0, a sign pair also forces the maximum nonnegative. Hence the mean strictly increases at fixed cardinality.

For the comparison of k pure sign pairs to 2k independent samples, the latter small-radius coefficient is the [independent-sample formula](https://github.com/eliottcassidy2000/abstract-structures/blob/2fe965670ac2d02bb313ba1cc9300d72565918b5/abstract-concepts/paley-minimax-ambiguity-range-tail-crossing.md) with m=2k:
```
C_ind = 2^(2k+1)(2k−1)/((2k−2)π^(2k)).
C_pair = (2/π)^k.
C_ind/C_pair = 2(2/π)^k (2k−1)/(2k−2).
```
It is <1 for k=3 and strictly decreases thereafter. Both small-radius exponents are k. Therefore for sufficiently small x>0 the paired CDF is strictly greater. Near the Hasse endpoint the paired survival is order √ε, while the independent survival is order ε, so the paired CDF is strictly smaller. This is genuine stochastic crossing at *equal option count*, in spite of the strict mean ordering.
