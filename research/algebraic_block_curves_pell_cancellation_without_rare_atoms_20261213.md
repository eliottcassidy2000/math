# Whole algebraic block curves can nearly coincide without rare atoms

**Status: PROVED in the local two-error spectral model.** Fix the [algebraic triangle with deficits √2/10 and √3/10](https://github.com/eliottcassidy2000/math/commit/0cbe50b23a562d910793fa6e24f6ee90ced3c5e7) at half-perimeter one, and fix the inner width to one. For any fixed k≥1, there are pairs of distinct dyadic masks, at exponent depth T along a Pell sequence, whose full scalene reliability curves have uniform distance Θ_k(T^(−k)). The masks have identical row-width, column-width, and area histograms. Each has at most 6(k+1) distinct shapes and every atom has probability bounded below by a positive constant depending only on k. This is a cancellation example, not a rare-block dilution example or a contradiction to [the sharp individual atom spacing](https://github.com/eliottcassidy2000/math/commit/df2f9713ebc204e7cd3e876223e6b64718f70b4b).

## A near-zero polynomial factor with exactly balanced mass

Use dyadic exponent variables U,V so the signed coefficient of U^i V^j is the difference of shape multiplicities at (2^i,2^j). Let d₁=√2/10 and d₂=√3/10. Choose Pell pairs a,b→∞ with 2a²−3b²=−1, e.g. from 2a+b√6=(2+√6)(5+2√6)^l. Then ε=a d₁−b d₂ has magnitude Θ(1/max(a,b)). Take
```
Q=(U−1)(V−1)(U−V),
P=Q (2^b U^a−2^a V^b)^k.
```
The positive and negative coefficients specify the two masks. Q(U,1)=Q(1,V)=Q(U,U)=0, proving the three histogram equalities literally. Hence the two masks have the same S kept cells, the same cut ranks, and identical equilateral curves. For a,b>2 the shifted six-term Q supports for different binomial indices are disjoint. The area-weighted unsigned contribution of term i of Q and binomial index j is
```
|q_i| 2^(i_row+i_col) binom(k,j) · 2^(k(a+b)).
```
Indeed the coefficient powers 2 and the shape area powers 2 compensate exactly. All normalized masses therefore depend only on i,j,k, and not on a,b. The maximum width exponent T is Θ_k(max(a,b)); the logarithm of S is likewise O_k(T). The two masks differ, and the [individual-atom criterion](https://github.com/eliottcassidy2000/math/commit/df2f9713ebc204e7cd3e876223e6b64718f70b4b) applies since area and inner width are common.

## Compare both conjugates uniformly, then transfer to the rates

On half-perimeter one the conjugate at s=1/(1+λ) is log₂ of the moment sum divided by s. In that sum take out the common coordinate log₂ S and set U=2·2^(−s d₁), V=2·2^(−s d₂). The signed difference of the remaining sums is P(U,V)/S. The binomial factor is
```
2^(a+b) 2^(−s b d₂) (2^(−s ε)−1).
```
Divide both sums by the positive common factor 2^(−s k b d₂). The remaining individual sums are uniformly bounded above and below for 0≤s≤1: their terms are a fixed positive mass list times 2^(−s jε) and fixed factors from Q. Their difference is a fixed nonzero normalization constant times Q(U,V)(2^(−s ε)−1)^k. Thus the difference of their log sums is O_k(s^k |ε|^k), by the mean value theorem. Dividing by s gives O_k(|ε|^k), uniformly including the endpoint s→0. At s=1, Q(U,V) is nonzero, the mean value theorem also gives a matching lower bound, and |2^(−ε)−1| is comparable to |ε|.

Taking the infimum defining each rate cannot increase the uniform difference. Conversely for any error exponent above both saturation points, the two rates equal their conjugates at s=1, so the lower bound is inherited. This proves the exact order across the full curves. Since k can be any fixed integer, polynomial coordinate spacing alone does not give a fixed-degree stability bound for the full inverse as the permitted number of shapes grows. For each k this example nevertheless has a fixed positive lower mass bound; no exponentially small block is needed.
