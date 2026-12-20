# Eventual balance beyond the universal three-gate activity threshold

For each fixed activity 0<q<1, balance is uniquely mean-optimal once the three-gate comparison dimension is sufficiently large. Thus [the universal threshold q=2/3](https://github.com/eliottcassidy2000/math/blob/440ef973b15631d80383df93a1e39e938947b76f/research/hadamard-gold32-biased-three-gate-concavity-threshold.md) concerns uniformity across dimensions, not eventual balance at fixed q.

Let P_n be the lazy-walk return probability after n steps with step probabilities q/2,1−q,q/2. The distance reward increments are q P_n. They are strictly positive and tend to zero. They also eventually strictly decrease: even steps always decrease, and for odd n the Fourier sign integral has one sign change from negative at |x|<2q−1 to positive above it. Any compact positive interval above this boundary eventually dominates the negative part exponentially. This also follows from [Cauchy's independent odd-length threshold ladder](https://github.com/eliottcassidy2000/math/blob/937d3356a1c2637def38f17e708281b32369e345/research/cauchy-gold32-lazy-walk-return-threshold-ladder.md).

An optimizer has no constant columns, so its three pair distances sum to 2m in dimension m. If the smallest distance lies below the start of strict decrease, move one unit from the largest distance to it. For large m the largest distance tends uniformly to infinity, so the sacrificed increment is smaller than the minimum of the finitely many increments at small indices. The new distances are feasible: each lies at most m and gives a nonnegative complementary singleton count. Once all distances lie in the strictly concave range, balancing uniquely maximizes the sum of rewards, proving eventual balance.

## The odd-distance cutoff as full activity approaches

Let ε=1−q and N(q) be the first odd n with P_n>=P_(n+1). Then

    2 ε N(q) = log(1/ε) + log log(1/ε) + log 2 + o(1).

This is the inverse of the odd-length threshold ladder and measures the onset of eventual concavity, not the first dimension where balance returns. To see the constant directly, put r=2q−1. For odd n the difference is I_+−I_-, where

    π I_+ = ∫_0^1 x^n sqrt((1−x)/(x+r)) dx,
    π I_- = ∫_0^r u^n sqrt((1+u)/(r−u)) du.

For r>=1/2 the relative error in freezing each smooth nonzero multiplier at the right endpoint is O(1/n), by the beta mean distance to that endpoint. Thus I_-/I_+ = (1+r)sqrt(r) r^n (2n+3)(1+O(1/n)), using B(n+1,1/2)/B(n+1,3/2)=2n+3. Set L=log(1/ε) and take odd n nearest (L+log L+c)/(2ε); the ratio tends to 2e^(−c). Bracket by c=log 2±δ for each δ>0 and use the single switch in n. For illustration ε=.01,.001,.0001,.00001 give first odd n 359,4941,62109,745391 respectively. This is an abstract gate result.
