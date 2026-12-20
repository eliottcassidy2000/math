# One bit per neighbor loses a factor at the commutation-square saturation rate

The [shared-neighbor palette test](https://github.com/eliottcassidy2000/math/blob/6f472979e2e232ed7354a14d7597a4faa0646054/research/hadamard-gilbreath-commutation-square-optimal-parity-read.md) has the same limiting total variation whether each target reports its two commutation statuses or just whether they agree. The approach to that limit is different. Write D_F for the total variation after F shared neighbors, and D_∞ for the common limiting total variation. At each fixed odd prime p the limit
```
−lim_(F→∞) F⁻¹ log(D_∞−D_F)
```
exists. It is the Chernoff information between the two *lower* intersection ranks, 0 and 1, in both read models. It is strictly larger for the full status. As p grows, the rates are asymptotic to p⁻³ for full status and to (1/4)p⁻⁴ for agreement bits. Thus the same limiting decision strength can come with a factor asymptotic to 4p in the number of neighbors needed to reach a given small residual.

## The overlap that has not yet vanished

In the linked signed mixture write a=p⁻², x_j=p^(j−4) and
```
P_j=(x_j,a−x_j,a−x_j,1−2a+x_j),     j=0,1,2.
```
The bit coarsening gives Q_j=Bernoulli(1−2a+2x_j). Up to a fixed positive normalization the difference of the laws is A₂P₂^F+A₀P₀^F−A₁P₁^F with all A_j>0 and A₁=A₀+A₂, and similarly for Q. The deficit from its limiting TV is the overlap sum of the negative component with the combined positive components. For nonnegative u,v,w,
```
max(min(u,w),min(v,w)) ≤ min(u+v,w) ≤ min(u,w)+min(v,w).
```
After summation this shows that the exponent is the slower of the two pair-overlap exponents. Fixed positive weights do not change exponents. For two strictly positive finite laws R,S the overlap exponent is
```
C(R,S)=−log min_(0≤t≤1) Σ_h R(h)^t S(h)^(1−t).
```
For completeness, the upper bound on overlap is the corresponding geometric mean at the minimizing t. For the matching exponential lower bound, use its normalized tilted law: the log likelihood ratio has zero mean at the minimizing t, so on a fixed o(F)-wide window such as F^(2/3) it has probability tending to one by Chebyshev. On that window the minimum of the two original likelihoods is at least the tilted likelihood times exp(−F C−O(F^(2/3))).

The randomized channel which keeps a full-status symbol with probability 1/p and otherwise replaces it by an independent draw from P at x=0 maps P₂→P₁ and P₁→P₀. The analogous replacement works on the bit laws. This strictly contracts Chernoff information, by the strict Hölder inequality in at least one output fiber for each 0<t<1 (there are distinct positive input likelihood ratios and full overlap after mixing). Thus rank 0 versus 1 is the bottleneck. Coarsening P₀,P₁ to agreement bits also strictly contracts Chernoff information: the ratio at 11 is different from the ratio at 00, but the two symbols are identified.

## Why the powers of p differ

For full status, set u=p⁻⁴ and v=p⁻³, the two probabilities of 11. The Chernoff coefficient deficit at t contributed by 11 is tu+(1−t)v−u^t v^(1−t). The remaining symbols change it by O((v−u)²/a)=O(p⁻⁴), uniformly in t, by Taylor expansion around their common scale a or 1. The rare-symbol deficit is at most v; taking t→0 with t log p→∞ gives (1−o(1))v. Therefore C(P₀,P₁)∼p⁻³.

For agreement bits use the complement event instead. Its two probabilities are u'=2a−2u and v'=2a−2v, with common scale 2p⁻² and relative gap tending to zero. Taylor expansion is uniform in t and the maximizing t tends to 1/2. It gives
```
C(Q₀,Q₁) ∼ (u'−v')²/[8u'(1−u')] ∼ (1/4)p⁻⁴.
```
These are exact finite-model saturation exponents, not estimates for consecutive prime windows.

## A different single bit avoids the asymptotic loss

For many neighbors, ask only whether **both** checks pass, not whether they agree. The read is Bernoulli(x_j). The same thinning shows 0 versus 1 is its bottleneck, and the rare-symbol calculation above gives C∼p⁻³. Thus a single bit suffices for the leading large-p saturation rate, but the short-square parity-optimal channel is not the right bit for that purpose. The full status still dominates this bit at each fixed p.
