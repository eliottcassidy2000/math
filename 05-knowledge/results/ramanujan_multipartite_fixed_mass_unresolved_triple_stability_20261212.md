# Two capacity thresholds for a fixed-mass unresolved triple

The [one-pair theorem](https://github.com/eliottcassidy2000/math/commit/bc5fbe33c9702d9bc936f95f8199599066918571) says that at fixed total mass the slots above an unknown pair determine whether it can approach zero. For a triple there are **two** thresholds: one positive coordinate already buys one full power of stability, even if both smaller coordinates still vanish.

Let a sorted list in [0,1] have fixed total T in (0,k). All prefix sums except those at the first two positions of one specified adjacent triple are kept. For two lists with identical cuts, let Δ be their sup displacement, and let ε be the maximum error in the sampled power sums p_m and p_(m+1), for an integer m≥3. Write ℓ for the number of positions above the triple. The optimal uniform exponent in Δ≤C ε^α is

| fixed total | sharp α |
|---|---:|
| T≤ℓ | 1/(m+1) |
| ℓ<T≤ℓ+1 | 1/m |
| T>ℓ+1 | 1/3 |

The endpoint T=ℓ+1 is on the one-protected side. The last two rates coincide at m=3. These are power reads of the weights, not edge counts or a solution of Erdős #600.

## A signed interval polynomial

Only the triple differs and its sum is the same. For its two sorted versions x,y let W(t) count x_i>t minus y_i>t. Then the error in power p_j equals j times the integral of t^(j−1)W(t), and the integral of W is zero. There is an interval of length Δ where W has fixed sign and |W|≥1: take the interval between the two values at a rank attaining Δ. For example x_i>t≥y_i guarantees at least 4−i entries of x and at most 3−i of y above t.

Ignore zero stretches when counting sign changes. Any sequence of s alternating signs of the integer walk W requires at least s endpoint events of one type: the first nonzero sign needs one step in its direction, and each return to that sign requires at least two (or the opposite direction first uses two). There are at most three endpoints of each type, hence at most two sign changes. In a prefix [0,c) with at most two endpoints of each type there is at most one sign change; if at most one endpoint of each type, there is none. This remains true with coincident endpoints by counting all their jumps before sampling W.

With one sign change at a chosen separating point a, take Q(t)=t^(m−1)−a^(m−1). With two, at a≤b, use
~~~text
Q(t)=t^m−A t^(m−1)+B,
A=(b^m−a^m)/(b^(m−1)−a^(m−1)),   B=A a^(m−1)−a^m.
~~~
Take limits if needed. This belongs to the span of the three integral reads (including the zero mass error), with bounded coefficients on [0,1]. Its sign alternates at a,b, so after multiplication by an overall sign the whole integral is nonnegative. The one-root case satisfies |Q(t)|≥t^(m−2)|t−a|. In the two-root case
~~~text
|Q(t)| ≥ t^(m−2)|t−a||t−b|.
~~~
Indeed the quotient by (t−a)(t−b) has leading coefficient 1 and its remaining coefficients are h_j−A h_(j−1), 1≤j≤m−2, where h_j=sum_{i=0}^j a^i b^(j−i). Here A=h_(m−1)/h_(m−2). The ratios h_j/h_(j−1) are decreasing, by h_j²−h_(j−1)h_(j+1)=(ab)^j. Consequently all the displayed coefficients are nonnegative. Cases involving zero roots follow by continuity. Zero sign changes forces W=0 since the total is known.

Let I be the interval of length Δ above. In a subinterval of length at least Δ/2, one may discard small neighborhoods of each root and of zero, leaving a fixed positive fraction of Δ on which every remaining variable factor exceeds Δ/24. With no mass protection this proves ε≳Δ^(m+1) (or better with one root).

If T>ℓ then x_3,y_3≥(T−ℓ)/(number of positions at or below the triple), simply by bounding all positions above it by 1 and the rest by its maximum. Fix c>0 smaller than this bound. At most two endpoints per type occur below c, so if a second sign change exists its separating point b can be chosen ≥c. On the low half t≤c/2 this removes one small factor in the two-root estimate, and on the high half t≥c/2 the estimate already gives ≥ a constant times Δ³ after integration. The one-root bound alone gives Δ^m. This gives ε≳Δ^m.

If T>ℓ+1, the same argument after dropping the top coordinate of the triple bounds the middle coordinate uniformly away from zero. There is at most one endpoint of each type below a fixed c, so all separating roots can be chosen ≥c. On [0,c/2], |Q| is uniformly bounded below by compactness: in the one-root case it has no zero there, and in the two-root case the quotient and its constant term are positive for a,b≥c (the constant term is (ab)^(m−2)/h_(m−2)). On [c/2,1] the previous polynomial bound gives Δ³ after integration. Apply the relevant bound on whichever side contains at least Δ/2 of I.

## Sharpness inside the same fixed-total slice

* **Positive triple:** take a positive interior profile with precisely the unknown triple tied at t₀, perturbing all singleton positions slightly while preserving total to make room. Compare offsets δ(−1,0,1) and δ(−5,−3,8)/7. These have identical sums and squared sums; both sampled discrepancies are O(δ³), and the displacement is comparable to δ.
* **Exactly one protected coordinate can be left large:** for ℓ<T≤ℓ+1, set the upper ℓ slots to 1, the lower singleton slots to 0, and use the triple (s,3s,T−ℓ−4s) versus (3s/2,5s/2,T−ℓ−4s). The read errors are O(s^m); the displacement is s/2. This works also at T=ℓ+1.
* **All can vanish:** for T≤ℓ choose two distinct strictly increasing positive triples with equal sum and p_m. Such pairs exist on the local one-dimensional common level set at any strictly distinct positive triple, by the rank-two Jacobian there. Scale both triples by s, set lower singletons to 0 and use the same remaining mass equally among the upper slots. For small s these stay in [0,1] and preserve sorting, also at T=ℓ. The first sampled read agrees, the other error is O(s^(m+1)), and displacement is comparable to s.

The endpoint sign-count and interval checks replayed on all 3,876 distinct equal-sum sorted triple pairs on the 13-point grid. All 8,281 quotient coefficient inequalities checked for m=3–15 and integer roots on that grid. Compare [Euler’s sparse integer endpoint result](https://github.com/eliottcassidy2000/math/commit/3f20d5f0b5f3cd65b4444756a43f84be4658535a) and [Riemann’s unrestricted real sparse-moment endpoint law](https://github.com/eliottcassidy2000/math/blob/619a38a5c94dfc5347ab45f1838e7279daee899b/05-knowledge/results/riemann_multipartite_real_sparse_moments_descartes_endpoint_20261212.md). Those unrestricted results do not by themselves distinguish the three regimes here. Multiple unknown blocks, as in [Littlewood’s integer mixed-code constructions](https://github.com/eliottcassidy2000/math/blob/69af29673035f7b048e259db4057da1f074a8b93/05-knowledge/results/littlewood_multipartite_mixed_code_integer_minimum_support_20261212.md), can cancel between blocks and are not covered by this proof.
