# Critical nested tower heights have a Poisson witness law

Use the fixed-size one-tag model of [the typical-height proof](https://github.com/eliottcassidy2000/math/blob/ed23b1bc9c2e925e5c6c56ba329624e9ed7b523d/research/riemann-marked-tower-typical-nested-height-root-log.md). Put t=t(n) at the mean-n geometric saddle. For a path of h rounds starting at a type of weight w with exact initial multiplicity a>=2, define the witness probability in that independent geometric model by

    p(w,a;t,h)=(1−e^(−tw))e^(−taw) · ∏_(j=0)^(h−2) (1−e^(−taw2^j))e^(−taw2^j).

Let Λ(n,h) be the sum of this quantity over all source types and a>=2, counting equal weights with their ordered-factorization multiplicities. Let b=√(2ρ log₂ n/(1+ρ)), with ζ(ρ)=2. If h=b+log₂b+O(1) is an integer sequence and Λ(n,h)→λ finite, then the number of witnesses in a uniform bank of exactly n leaves converges to Poisson(λ), and

    P(height < h) → exp(−λ).

This gives the transition probability in terms of a single explicitly summed activity, supplementing the [two-height centering](https://github.com/eliottcassidy2000/math/blob/8e6134a9f24cd561d394670d0d570dedff453da3/research/cauchy-marked-tower-typical-height-loglog-centering.md). It does not yet give a closed-form asymptotic for Λ in terms of distance to the integer center.

## Conflict bound

Two different witness paths coexist exactly when their named type paths are disjoint, by the [carry path description](https://github.com/eliottcassidy2000/math/blob/004d6540cbdcd9ec7f0885aada428ecddcb74590/research/gauss-marked-tower-one-tag-spectrum-and-carry-path-count.md). At a fixed type, at most h−1 paths can use it as a parked type: given the offset, undo the prescribed leading twos and then undo the unique first arity. Each such path has probability at most 4^(−(h−1)), since a geometric probability of exactly one is at most 1/4. All paths sourced at a specified type together also have probability at most 4^(−(h−1)): the source multiplicity events are disjoint and the remaining factors have that upper bound. Thus the sum of activities conflicting with any witness, including itself, is O(h²4^(−h)). For bounded total activity the sum of products of activities over disjoint ordered k-tuples equals Λ^k+o(1), for every fixed k.

## Exact size does not change the factorial moments

Keep witnesses whose last parked weight obeys taw2^(h−2)<=h². The omitted total activity is o(1). Indeed the global saddle estimate in the typical-height proof can be run on the tail y=taw2^(h−2)>h², splitting exp(−y) into two halves, bounding one by exp(−h²/2) and repeating the gamma bound with the other. The result is exp(ρ log(1/t)−(log 2)h²/2+O(h log h)−h²/2)=o(1) in the stated h regime. This also bounds the expected number omitted at fixed n by a constant times the same activity, using the uniform removed-type point-probability bound.

Fix any ordered k-tuple of disjoint retained witnesses. The imposed total is O_k(h²/t), because the parked weights are a doubling chain and the imposed source total is the first weight. Deleting the O_k(h) named types also removes at most O_k(h/t) mean and O_k(h/t²) variance, by geometric moment bounds per type. Relative to σ≍t^(−1−ρ/2) the target shift is o(σ) and the removed variance is o(σ²). The Fourier proof at the saddle applies uniformly to these remaining totals: the envelope survives O_k(h) deletions, third moments only decrease, and the shifted central Fourier integral tends to the same Gaussian value. Hence the probability ratio for conditioning is 1+o(1) uniformly on these k-tuples.

Incompatible tuples have probability zero; for the retained disjoint ones multiply their independent probabilities by this uniform ratio. The resulting fixed-n factorial moments of the retained witness count tend to λ^k. This gives Poisson convergence, and the omitted count vanishes in probability. Height is at least h exactly when at least one witness occurs, which gives the claimed transition.
