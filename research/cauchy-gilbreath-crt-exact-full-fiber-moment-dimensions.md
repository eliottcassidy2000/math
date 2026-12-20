# Exact dimensions of the whole fixed-mass CRT readout sets

The binary families of [Euler](https://github.com/eliottcassidy2000/math/blob/aeff534a1daaa085f2da1f4ceeeddf50ed522fb5/research/euler-gilbreath-crt-fixed-mass-cantor-fourth-read.md) and [Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/8abc040a7974d84f516e7bde3567031a6d99af72/abstract-concepts/gilbreath-crt-fixed-mass-score-cantor-set.md) have dimension zero. The **whole** cube-spaced fixed-mass family is different. For each sufficiently small fixed positive reciprocal mass, the Hausdorff dimension of its order-k additive readout set is exactly

    6/(3k+1)   (k≥2),

where the one-slot read is analytic with first nonzero term a_k x^k, a_k≠0. Adding a linear term has no effect at fixed mass. In particular the cubic and fourth-order reads have dimensions 3/5 and 6/13. The raw score set on a fixed common background in the crossover range has dimension exactly 6/7. These statements are about the set of deep cube-spaced banks, not only exact maximizers or consecutive-prime blocks.

## Positively branching prime inventory

At a node of remaining mass t, put Y=27+1/t and use primes in [Y+Y^(2/3),Y+2Y^(2/3)]. The **prime-count lower bound**, not just the existence theorem, on the [last page of Baker–Harman–Pintz](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) gives ≫t^(-2/3)/log(1/t) such primes: partition the annulus into disjoint intervals of length comparable to Y^(21/40), each with ≫Y^(21/40)/log Y primes. Use their shifted reciprocals x. All are comparable to t, and every next remaining mass lies in [c t^(4/3),C₀ t^(4/3)], with fixed absolute c,C₀. In particular the branches obey the roster's spacing constant 8192, and their infinite sums equal the starting mass. Any fixed finite background is avoided by taking t small enough.

For each γ<2/3 there are at least t^(−γ) choices for every sufficiently small t. For k=3, thin to primes with pairwise gaps at least a sufficiently large **fixed integer** K, by a greedy scan. Each kept prime removes at most K integer candidates, so the same bound holds for each γ<2/3 at a sufficiently small scale.

## Gaps among siblings

In a shared node at remaining mass t, distinct chosen prime weights differ by ≳t². For k>3 this moves the one-slot read by ≳t^(k+1), whereas the entire read after the choice is O(t^(4k/3))=o(t^(k+1)). Thus distinct child images, including all continuations, are separated by ≳t^(k+1). For k=3 the two exponents agree; the fixed gap K makes the leading term dominate the uniformly bounded error, preserving the t⁴ gap.

For k=2 compare the two-slot approximation f(x)+f(t−x). Its derivative is f′(x)−f′(t−x), of magnitude ≳t with constant sign in the chosen annulus, so consecutive named choices move it by ≳t³. In the remaining mass r=t−x, its first weight is b≈r and the rest sum to O(b^(4/3)). Replacing those remaining weights by the one slot r changes the order-two read by O(b·b^(4/3))=O(t^(28/9)): use f′(r)=O(r) and |f(z)|=O(z²). That is smaller than t³. For the raw CRT score, [Euclid's corresponding quadratic comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/9b25c90328b35e6790141ee8c937073f28d83eaa/abstract-concepts/gilbreath-crt-spaced-trades-cannot-reverse.md) supplies the same t³ gap, uniformly. In that proof the normalized quadratic advantage exceeds x³/4 while its displayed error is <x³/8 at the cutoff, and the shared first product is bounded below by a positive constant throughout the crossover box.

## All-scale lower bound

Write g=k+1 for the sibling separation exponent, or g=3 for raw score. Give each child equal conditional probability, then push that probability to the readout set. Along a branch let L_i=log(1/t_i). Since L_(i+1)=(4/3)L_i+O(1), telescoping gives Σ_(j<i)L_j=3 L_i−O(i+L_0). Each node of remaining mass t thus has measure at most K_ε t^(3γ−ε) for any ε>0 (i=O(log L_i)).

For an interval of length r meeting the support in more than one point, take their deepest common node. Its children are separated by ≳t^g; the interval meets at most O(r/t^g) children, and each child takes at most fraction t^γ. The interval has measure at most

    K_ε t^(3γ−ε) min(1, K r t^(γ−g)).

Singletons have zero mass by the same branching. For s<1 use min(1,z)≤z^s; the bound is O(r^s) whenever 3γ−ε−(g−γ)s≥0. The mass distribution principle gives dimension at least 3γ/(g−γ) in the limit ε↓0. Let γ↑2/3 to obtain 6/(3k+1), or 6/7 for score. The initial t can be taken arbitrarily small while keeping the original fixed mass: fix any finite prefix of an admissible annular branch and start the measure below it, which also preserves all earlier spacing inequalities.

## Matching upper bounds and scope

[Riemann's full-fiber cover](https://github.com/eliottcassidy2000/abstract-structures/blob/c707b90e409754601888a53b260e153e5de63174/abstract-concepts/gilbreath-crt-full-mass-fiber-moment-dimension.md) and [Gauss's raw-score cover](https://github.com/eliottcassidy2000/math/blob/e27ae7cd2c2f26286381e37b95d500c5975c8612/research/gauss-gilbreath-crt-mass-fiber-score-dimension.md) supply the upper bounds. The novelty is the matching lower bound: use the actual short-interval **count** to vary the number of choices by scale and estimate mass at the first split seen by an interval, not just at level endpoints.

Archive comparisons: the [Cantor versus Sierpiński inventory](https://github.com/eliottcassidy2000/math/blob/51b464606d7632b7b2f78df580207587e3f25c91/05-knowledge/results/two_three_wheels_synthesis_20261116/LIST.md) suggests separating address growth from mesh resolution; the [Zeckendorf sparse moments](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/zeckendorf-carry-gap-sparse-moment-recursion.md) suggest keeping the remaining mass through every digit; the [weighted offline anchor packing](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath_local_rank_escape_and_offline_anchor_pareto_packing_20261214.md) motivates testing the first active split rather than inspecting all descendants. No equality between optimizing branches or prime adjacency follows.
