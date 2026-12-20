# Higher rare-event layers of the all-width prime-square loss

For a uniform integer start N in [X,2X), let B(N,k) be the sum of v_p log p over p>k whose valuation v_p in ∏_(0≤i<k)(N+i) is at least two. Let
```
M_K=max_(K≤k≤X) B(N,k)/k,   T_K=K M_K/(2 log K).
```
Here K is an integer tending to infinity. Fix an integer r≥1 and ε>0, and suppose K≤X^(1/(2(r+1))−ε). Then for fixed r−1<z≤r,
```
(log K)^r Pr(T_K≥z) → [1+r log(r/z)]/r!.
```
For fixed z>r the same normalized probability tends to zero. This continues the [one-mark rare-event law](https://github.com/eliottcassidy2000/math/blob/0a9a13038dbbb0277d2504d51192d73a8d7fe778/research/lagrange-erdos935-maximal-square-rare-event-law.md) to higher layers, with a shorter height range. For example, between 1 and 2 the tail is (1/2+log(2/z))/(log K)^2, not the tail of one unusually large square.

There is a finer law at the upper edge. For any fixed real y,
```
(log K)^r Pr(T_K≥r+y/log K)
   → (1/r!) exp(−y_+) Σ_(j=0)^(r−1) y_+^j/j!,   y_+=max(y,0).
```
The edge is governed by the sum of r independent exponential prime-size marks. All statements concern the frequency over starts; they do not give an all-starts bound or settle #935.

## Trim at the precision of the r-th layer

Write L=log K, truncate widths above W=K L^(r+1) (rounding cutoffs harmless), and truncate primes above Y=K L^(2r+2). The elementary dyadic first-moment estimate in the one-mark proof gives E M_H≪1/H for H≥K: after doubling a width band, the expected large-square valuation mass is O(1), using Σ_(p>t)Σ_(j≥2) log p/p^j≪1/t. By Markov, discarded widths cause an exceedance of any fixed positive height with probability O(K/(WL))=o(L^(−r)). Prime powers are counted in actual enlarged intervals: for p^j≤3X the number of multiples is O(X/p^j), and otherwise there are none. Consequently the probability of any square with p>Y in the first W sites is O(W/(Y log Y))=o(L^(−r)), and that of any cube with p>K there is O(W/(K² log K))=o(L^(−r)). Thus the remaining contributing marks are ordinary squares.

A possible early mark is (p,i) with K<p≤Y and 0≤i<min(W,p−1), satisfying p² | N+i. Only one mark per prime is possible, as p² exceeds its allowed offset range. The sum of the model masses 1/p² over those marks is O((1+log(W/K))/L)=O(log L/L). For j distinct named primes and their offsets, CRT gives probability ∏p^(−2)+O(1/X). For every j≤r+1 the sum of these rounding errors is O((Wπ(Y))^j/X)=o(L^(−r)), by the fixed exponent slack. The factorial bound at j=r+1 gives probability o(L^(−r)) of more than r early marks, and replacing a count of suitable r-tuples by their union costs at most a constant times that (r+1)-st factorial moment. These are actual congruence counts, not an independent-prime assumption.

## The common first width

Each remaining single mark has height at most log Y/L=1+o(1). Hence on either threshold in the theorem, for large K, an exceedance needs all r marks simultaneously active. Their first common width is k₀=max(K,i₁+1,...,iᵣ+1); it works only if every p_j>k₀. If it works, the best simultaneous height is
```
(K/k₀) Σ_j log(p_j)/L.
```
Keeping the shared width is essential: a sum of separate first-hit maxima would give a different law.

On an exceedance k₀≤C_r K (C may also depend on the fixed threshold), since log Y/L→1. For such tuples the contribution of any p>AK, for fixed A, is O(1/(A L^r)) plus the already negligible CRT rounding error: sum O(K) offsets per prime, use Σ_(p>AK)p^(−2)≪1/(AK log(AK)), and sum the other r−1 primes likewise. Thus one may compute on compact t=p/K≤A and then take A→∞. Repeated primes omitted from the product sum have negligible mass since a single prime has O(1/K) total mark weight on this compact width range.

Put u_j=(i_j+1)/K, t_j=p_j/K, w=max(1,u₁,...,uᵣ). On compact ranges the PNT and the offset Riemann sums give the r-mark measure
```
(1/r!) ∏_j (du_j dt_j/t_j²),  with t_j>w.
```
The factor 1/r! removes the ordering. For r−1<z<r, the height condition is w≤r/z in the limit. Integrating out t gives w^(−r). The unit u-cube contributes 1 and the max-coordinate shells above it contribute r·dw/w. This yields (1+r log(r/z))/r!. For z>r, no r marks suffice after compact truncation, giving zero.

The same calculation gives a higher-order version of the [joint argmax mark](https://github.com/eliottcassidy2000/abstract-structures/blob/fd71394a86f2f104482ea39f908e4ba88bdf4ff3/abstract-concepts/erdos935-rare-square-argmax-prime-ratio.md): conditional on an exceedance strictly inside the r-th layer, k₀/K has an atom at 1 and density proportional to r/w on (1,r/z), and the unordered ratios p_j/k₀ are r independent Pareto(1) marks, independent of w. This follows by t_j=w v_j in the same integral. It identifies the actual first maximizing width except on events already discarded at o(L^(−r)) (or compact-truncation mass tending to zero).

## Resolve the edge atom

On compact t_j, the threshold r+y/L forces k₀/K=1+O(1/L). Tuples with k₀>K in this band contribute o(L^(−r)), since at least one offset lies in an O(K/L) strip and the prime masses are bounded. So all contributions at the edge can be read on k₀=K. The r offset coordinates contribute unit volume and the remaining constraint is exactly Σ_j log t_j≥y. Substitution t_j=exp(u_j) gives r independent standard exponentials, with one factor 1/r!. The boundary is null for their density, and the compact-prime truncation can be removed by the preceding bound. This proves the edge formula including z=r.

The [factorial square-loss bound](https://github.com/eliottcassidy2000/math/blob/975dba5bc6c9c04ee43337ca45ce4411808959d7/research/erdos935-maximal-square-loss-factorial-tail.md) supplies the named CRT marks; the [simultaneous reserve](https://github.com/eliottcassidy2000/math/blob/1a19a9d03324b528c8fea5897a8df087dce7c276/research/shannon-erdos935-simultaneous-exact-singleton-reserve.md) separates the large-square loss from the base mass; and the [Collatz first-hit budget](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) supplies a distinct example where a shared hitting coordinate is lost by optimizing the two arms separately. None of these frequency laws proves the pointwise inequality.

## Post-peak amount across all higher layers

After [Euclid's single-mark integration law](https://github.com/eliottcassidy2000/abstract-structures/blob/5542baeb09112347202e2323c255475ffd1fd70d/abstract-concepts/erdos935-rare-square-post-peak-area-uniform.md), let k_* be the first maximizing width and define the post-peak weighted amount by

    A_K = (K/(2 log K)) Σ_(k=k_*)^floor(X) B(N,k)/k².

Conditional on T_K≥z for fixed r−1<z<r, A_K/T_K converges to the **average of r independent Uniform[0,1] variables**, independently of the limiting peak. At the integer edge T_K≥r+y/log K, it instead converges to the average of (1−exp(−E_j)) for independent Exp(1) variables E_j conditioned on ΣE_j≥max(y,0). In particular the interior law is uniform only at r=1.

Indeed in the truncated r-mark event the first maximizing width is k₀. A mark p_j contributes until width p_j−1, and the sum of k^(−2) over those widths is 1/k₀−1/p_j+O(1/k₀²). Divide by the actual peak and use log p_j/log K→1 on compact prime ranges, to obtain the average of 1−k₀/p_j. The joint ratio law above makes these independent uniforms in the interior. At the edge k₀=K and the Gamma selection conditions the same ratios via their logarithms. The conditional truncation is legitimate also for the accumulated amount: E B(N,k)≪1 uniformly by the same marked prime-power bound, so the expected contribution from k>W is O(K/(W log K))=o((log K)^(−r)). For primes beyond Y or cubes at early widths use the already negligible event bounds. The statements hold in the height range of the theorem.
