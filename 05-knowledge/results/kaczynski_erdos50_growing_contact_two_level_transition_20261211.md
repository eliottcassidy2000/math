# The first growing-contact transition in the late prime tail

The [fixed-contact law](https://app.slack.com/archives/C0CR5PHT4LR/p1796995650240769) and [Hadamard's growing-contact range](https://app.slack.com/archives/C0CR5PHT4LR/p1796995817708189) can be extended to the point where one extra contact actually competes. Put ε=1/log y, L=log log y, and T_y=Σ_(p>y) B_p log(p/(p−1)) as before. Fix s_0>0 and assume s∈[s_0,1]. Let k be comparable to L and suppose
```
 k log((s+1)/s) = L + O(log L).
```
Define A_j(q)=ε^j e^q q^j/(j!)². Uniformly in this window,
```
 P(y T_y>k−s) = (1+o(1)) [A_k(s)+A_(k+1)(s+1)].
```
The two terms come from exactly k and k+1 contacts above scaled cutoff ε^(3k+9), respectively. If
```
  v = −L + k log((s+1)/s) − 2 log(k+1) + 1 + log(s+1)
```
tends to a finite real number, their conditional weights tend to 1/(1+e^v) and e^v/(1+e^v). Phases outside the window need not be inferred from this theorem. The leading k-contact formula also holds below this transition whenever k≫sqrt(L) and k log((s+1)/s)≤L; the same proof combined with Hadamard's earlier range covers smaller k.

## Cutoff and the prime measure

Let ρ=ε^(3k+9). The discarded sum of scaled jumps has mean O(ερ), by the prime sum of y/p² over p≫y/ρ. Its probability of exceeding ε^(k+2) is o(A_k(s)), by Markov. The mean number of contacts above ρ is O(ε log(1/ρ))=o(1). Their exact packet probabilities are given by products of odds 1/(p−1), with the common factor for no other activations equal to 1+o(1).

Uniformly at these scales the prime odds measure on [ρ,1] is (1+o(1/k))ε dz/z, in bins of width ε^(5k+20) (shorten the end bins only by merging them). To see this, use the classical prime number theorem with exp(−c√log y) relative error at endpoints after partial summation. Endpoint scales and relative bin widths are exp(±O(L²)), much larger than this error. Throughout the range log(p)/log y=1+O(L²/log y). Moving z from y/p to y log(p/(p−1)) costs O(1/y); the support above 1 adds only an endpoint shift of that size. A packet of O(k) contacts changes threshold by at most O(k) times the bin width. The mass of duplicated primes in any fixed ordered packet is negligible versus A_k(s): its upper bound is O(k²/y) times a power of the total mass and is exp(−exp(L)+O(L²)), whereas A_k(s)=exp(−O(L²)). These reductions preserve packet probabilities relatively when their main terms are comparable, and suffice for the upper bounds below. The minimum-contact count is at least k unless s=1 and the k−1 contacts are all within ε^(k+2)+O(k/y) of 1; the latter packet is negligible by the same prime interval estimate.

## An exponential tilt controls all excess packets

With θ comparable to k and q bounded away from zero, the truncated tilted activity satisfies
```
 I(θ)=∫_ρ^1 e^(θ z) dz/z = (e^θ/θ)(1+O(1/θ))
```
uniformly when k≫sqrt L and k=O(L). Split at z=1/2 and integrate the upper half by parts; the lower half is bounded by e^(θ/2) log(1/ρ). For all packets with j≥j_0, exponential Markov on the truncated actual prime measure gives the upper bound
```
 e^(−θ(k−s−ε^(k+2))) Σ_(j≥j_0) [(1+o(1/k)) ε I(θ)]^j/j!.
```
Use θ=j_0/(j_0−k+s). In the uses below, ε I(θ) is exponentially small in L, since (s+ℓ)log(1+1/s)>1 for ℓ=1,2. The sum is bounded by a constant times its first term. With j_0=k+ℓ for fixed ℓ∈{1,2}, Stirling bounds its ratio to A_k(s) by
```
 O( sqrt(k) ε^ℓ ((s+ℓ)/s)^k / k^(2ℓ) ).
```
For ℓ=2 at the stated window this is exponentially small in L, because 1+2/s<(1+1/s)² uniformly. With ℓ=1 below the window side k log((s+1)/s)≤L it is o(1). For either individual packet j=k or k+1, the same argument with θ=j/(j−k+s) shows that having at least one z≤1/2 is exponentially negligible relative to A_j(j−k+s): the tilted factor for a specified such contact is smaller by O(θ log(1/ρ)e^(−θ/2)); the remaining Stirling loss is only O(√k). This last θ need not give exponentially small total activity when j=k, since the packet order is fixed in that estimate.

## Two surviving simplex integrals

For j=k,k+1, let q=j−k+s, so q∈[s_0,2]. On the remaining packet require all deficits d=1−z≤1/2 and Σd<q. Relative to uniform on the simplex Σd<q, the removed corners have probability O(j(1−1/(2q))_+^j). On the retained part, Σd=q+o_P(1) and Σd²=o_P(1), for example by the elementary simplex moments. The product ∏(1−d)^(-1) is bounded there by e^(2q), and converges in probability to e^q. The corresponding integral is therefore (1+o(1))e^q q^j/j!, uniformly. Mesh and tiny-tail threshold shifts change q by o(1/k) and have no effect here. The prime packet measure and unordered count give ε^j/j!, proving the two terms. Their explicit ratio is e^v. This is a theorem about late independent prime contacts, not the full derivative in Erdős #50.
