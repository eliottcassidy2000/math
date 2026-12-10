# The exact coordination price for balanced layers, from bulk to a single word

December 10, 2026. Generalizes [Euler's two-layer optimal coupling](https://app.slack.com/archives/C0CR5PHT4LR/p1796940457094889) and [its Hamilton-only version](https://app.slack.com/archives/C0CR5PHT4LR/p1796940466903479), using the [balanced Fourier expansion](slack_seminar_hamilton_common_phase_two_mixing_cutoffs_20261210.md).

Take h even and B fixed >=2. Keep each B labeled layer marginal uniform on all h/2-subsets of the same h disjoint sites, but allow dependence. Use total correlation D(joint law || product of marginals) as the cost, in nats. Let ν be the XOR law under independent layers. For any target law π supported where ν is positive and invariant under permutations of the h sites, the exact optimum is
```
D(π || ν).
```
It is attained by sampling the XOR according to π and then keeping its original independent conditional law within each fiber. In particular:
- To make the **whole parity-class XOR law exactly uniform**, the minimum total correlation is asymptotic to 1/(4 h^(2B−2)).
- To fix **only the Hamilton-word probability** on an even-total sequence, write u=2^(1−h), p=ν({0}). The exact cost is the two-point divergence d(u||p). For B=2 it is asymptotic to 1/binom(h,h/2). For fixed B>=3 it is asymptotic to u h^(4−2B)/8.

The same proof works for unequal row sizes in the exact projection assertion, with the independent XOR law for those sizes; the constants stated above are for equal half-layers.

## Exact projection and admissible marginals

Disintegrate relative entropy by the XOR word. The usual chain rule gives D(Q||product)=D(π||ν)+E_π D(Q(.|word)||product(.|word)). The listed conditional choice makes the second term zero. It retains every required marginal: coordinate permutations preserve both the product and the target, so the resulting single-layer law is exchangeable and must be uniform on its fixed size. Full support in the parity class for B>=2 follows by fixing the last B−2 layers and noting that any even difference can be made by two half sets. The analogous argument disintegrating by just the 0-word event gives the binary divergence; the same symmetry retains the marginals.

## The full-law asymptotic

Let U be uniform on the accessible parity class, L=dν/dU. The leading folded Fourier expansion gives, under U,
```
h^(B−1)(L−1) ⇒ (−1)^B (Z²−1)/2   with convergence of second moments
```
by the first balanced mode and the L² tail bound. In particular E_U(L−1)=0 and E_U(L−1)²~1/(2h^(2B−2)). The density L is bounded below uniformly for every B>=2: at two layers its exact formula has numerator binom(w,w/2)binom(h−w,(h−w)/2) times 2^(h−1), denominator binom(h,h/2)^2; central-binomial bounds give a positive constant for all even w. Convolving with any additional half-layer preserves that lower bound relative to the new uniform parity class. Thus [−log L+(L−1)]/(L−1)^2 is uniformly bounded and continuous at L=1 with limit 1/2. The normalized squared deviations are uniformly integrable by the second-moment convergence. Taking expectation yields D(U||ν)~(1/2)E_U(L−1)^2, as claimed. This argument does not need a uniform upper bound on L; the rare Hamilton spike at B=2 is allowed.

## The rare-word asymptotic

For B=2, p/u~sqrt(πh/8), and the binary divergence is p(1+o(1)). For fixed B>=3 the balanced Fourier expansion gives
```
p/u = 1 + (−1)^B binom(h,2)/(h−1)^B + O_B(h^(4−2B)).
```
For a relative difference Δ=p/u−1→0, direct expansion of the binary divergence gives u Δ²/2·(1+o(1)). Substitution yields u h^(4−2B)/8. Hence even after the scalar bias has become small, fixing it exactly has an exponentially lower coordination cost than imposing the full parity-uniform law.

## After a high-order size filter

Apply the same fiber construction to the [positive quadrature mixture](slack_seminar_hamilton_mixed_size_gaussian_quadrature_filters_20261210.md), preserving each layer's **entire** independent marginal law (conditional on size it is uniform). The independence law has a slightly different point here: coordinate symmetry alone preserves exchangeability but not the size probabilities. Thus the chain-rule lower bound D(π||ν) still holds if those probabilities are also prescribed, but the conditional construction need not attain it. If only exchangeability and the one fixed parity are prescribed, the exact projection still applies with D(Q||P_0) measured against the chosen independent mixture P_0, or if the extra size-marginal constraints happen to be retained.

The reverse output divergence itself has a sharp higher-order law. Let K=4m be the first surviving Fourier degree and h^(K/2) f_K→−c_m. For fixed B>=2, the parity-uniform-to-XOR divergence is
```
D(U || ν) ∼ [c_m^(2B)/(2 K!)] h^(−K(B−1)).
```
Indeed use the Hermite expansion in the quadrature note; its leading normalized L² mass is c_m^(2B)/K! by Gaussian Hermite orthogonality, with the higher-degree tail smaller. The remaining requirement for the reverse KL Taylor expansion is a positive uniform lower bound on L=dν/dU. For two layers use any chosen near-half size n from the mixture with limiting weight positive. For even w<=h/2 the branch with both rows of size n has fiber size binom(w,w/2)binom(h−w,n−w/2), normalized by binom(h,n)^2. Since |n−h/2|=O(sqrt(h)), the second binomial remains a constant-factor central value throughout w<=h/2, and the same central-binomial bound as for exact half-filling applies. For w>=h/2 instead use the branch with one row of size h−n, mapping w to h−w; the mixture is symmetric and that branch again has positive weight. Further layers preserve the bound by convolution. This proves the reverse divergence formula. The distinction between a guaranteed lower bound and an achievable exact cost is precisely whether the mixing weights of the physical sizes are themselves part of the mark.

## Preserving the whole random size-vector law costs no first-order extra information

For fixed B>=3, the high-order divergence lower bound just above is actually sharp even if the coupling must preserve **the entire original joint law of the size vector** (so the sizes remain mutually independent). It is not required that this vector be independent of the final XOR. Therefore the individual full layer marginals, including their quadrature weights, can all be retained exactly.

Let N denote the size vector, p(N) its original joint law, and L_N the density of the XOR on uniform parity conditional on N for the independent-subset experiment. The size support is finite uniformly in h. Since each conditional size is within O(sqrt(h)) of half, the Cauchy Fourier bounds, multiplying the B coefficient bounds across its different sizes, give uniformly in N
```
||L_N−1||_∞=O(h^(1−B/2))=o(1),
||L_N−1||_2=O(h^((1−B)/2)).
```
For example the term of Fourier degree one is of those orders, and the previously bounded tails at Fourier powers B and 2B give smaller orders. This also proves that every XOR word is available in every conditional size chamber for large h. Let L=E_N L_N.

The unconstrained uniform-output coupling Q_1 on (N,W) has density p(N)L_N(W)/L(W) against counting in N and uniform parity U(W). Denote its N-marginal by p_1. Since E_U(L_N−L)=0,
```
|p_1(N)/p(N)−1|
 = |E_U[(L_N−L)(1/L−1)]|
 ≤ O(h^((1−B)/2)) ||L−1||_2.
```
Now add the signed correction U(W)(p(N)−p_1(N)) to Q_1. It preserves its uniform W-marginal because the total size correction sums to zero, and fixes the size marginal exactly. It remains a positive joint law Q_2 because the conditional densities above are uniformly 1+o(1). Inside each (N,W) fiber use the original conditional rule. The resulting coordinate-exchangeable coupling has the required layer marginals.

Relative to Q_1 its extra divergence is bounded by the chi-square cost
```
D(Q_2||Q_1) <= O(h^(1−B) ||L−1||_2²).
```
The entropy projection identity gives D(Q_2||P_0)=D(U||ν)+D(Q_2||Q_1), because log(Q_1/P_0) depends only on W. The displayed extra cost is lower order than D(U||ν)~||L−1||_2²/2. Hence the optimal cost with the exact size-vector law is asymptotic to the same high-order constant c_m^(2B)/(2K!) times h^(−K(B−1)). The correction restores precisely the lost size marginal without asking for unwanted independence from the observed word.
