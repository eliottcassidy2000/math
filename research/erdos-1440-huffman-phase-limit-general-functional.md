# A universal phase functional for binary Huffman rounding

**Proved.** Resolves the rounding step for the [growing-count resonance limits](https://github.com/eliottcassidy2000/math/blob/7a34eed17c0216fea89a886653446a40d479ba3d/research/hardy-gilbreath-growing-count-congruence-phase-lock.md). No uniform-phase hypothesis is needed. For a finite positive probability list p with max p_i→0, let μ be the limiting distribution on the circle of s_i={−log₂ p_i} when i is sampled from p. Then the optimal prefix redundancy has the exact limit
```
R(μ) = max_(0≤u≤1) [ u−2^u + ∫(2^({s+u})−{s+u}) dμ(s) ].
```
It applies to each subsequential phase limit of the correlated 1440 checksum source, including Hardy's wrapped quadratic Gaussian. It also covers atomic measures. The proof below gives a finite error bound max p_i, independently of the number of symbols.

Fix λ=2^u∈[1,2]. Minimize p_i l+λ2^(−l) over integer lengths l≥0. Once max p_i<1/2, a minimizer is l=floor(log₂(λ/p_i)); if the logarithm is integral then l−1 also minimizes. This follows from the successive difference p_i−λ2^(−l−1). Write v_i={s_i+u}. The minimized expected length minus entropy is u−E v, while the Kraft sum is λ^(−1)E 2^v. Thus the usual Lagrange lower bound for any feasible prefix code's redundancy is
```
D_p(u)=u−2^u+E(2^v−v).
```
Both tied lengths give this same bound.

The Kraft sum of the longer choices as a function of λ is decreasing with downward jumps at the ties. At λ=1 it is at least one; at λ=2 at most one. Hence at some λ*∈[1,2] it either equals one or crosses one at a collection of ties. Take the longer lengths at all such ties first; then shorten a subset of those tied codewords so that the Kraft sum remains ≤1 and its slack is less than the largest tied increment. This follows by adding increments as long as they fit, since shortening all of them reaches at least one. Each possible increment is 2^(−l)=p_i/λ*, hence λ* times the slack is at most max p_i. Kraft's theorem yields a binary prefix code with these lengths. The chosen lengths are still individual Lagrange minimizers, so its redundancy is D_p(log₂ λ*) plus λ* times the slack. Therefore the exact finite bound is
```
max_u D_p(u) ≤ R_opt(p) ≤ max_u D_p(u)+max_i p_i .
```

The periodic function g(v)=2^{v}−v on [0,1] has matching endpoints g(0)=g(1)=1 and is continuous on the circle. Thus weak convergence of the information-phase measures implies uniform convergence of D_p(u) on the compact u interval (translations of g are uniformly equicontinuous; use a finite mesh). Taking maxima and letting max p_i vanish proves the claimed functional, even when the limiting measure has atoms.

## Controls

For the uniform phase law, ∫g=1/ln2−1/2 and maximizing u−2^u gives the [universal diffuse rounding constant](https://github.com/eliottcassidy2000/math/blob/50b060cb661b70cd9463d9dd754c6353e1e88b9e/research/erdos-1440-joint-prefix-exact-huffman-constant.md), log₂(1/ln2)−1/2.

For arbitrary μ, g(v)≤1 by convexity and matching endpoints, so the limiting redundancy is at most 1+log₂(1/ln2)−1/ln2=0.08607133… bits. The maximum is attainable with a single information phase chosen to align v=0 at the maximizing u. For a point mass at θ the formula recovers 2−2^(1−θ)−θ (choose the crossing multiplier where the two lengths tie). Thus it includes the [deterministic-resonant controls](https://github.com/eliottcassidy2000/math/blob/d858db5ef39bff6fad9847f9334852bd551943d1/research/gauss-gilbreath-1440-correlated-framing-rounding-spectrum.md) without assuming a continuous phase.

For Hardy's wrapped quadratic Gaussian, take μ to be the wrapped law of θ+Z²/(2 ln2), or its linear-plus-quadratic version for finite resonance. The integral and the one-dimensional maximum above are the exact rounding constant for that subsequence, rather than the uniform-phase constant. The result is a statement about the finite checksum source, not prime-gap frequencies.
