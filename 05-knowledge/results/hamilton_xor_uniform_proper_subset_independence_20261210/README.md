# Exact uniform XOR with every proper set of balanced layers independent

Euler's two-layer repair and Kaczynski's many-layer extension keep each balanced layer marginally uniform. We can impose a much stronger condition: for every even number B=2m of layers, every proper subset is jointly independent, yet the aggregate XOR is exactly uniform on its allowed parity class. This is for the shared-phase XOR model, not the arbitrary physical matching walk.

Let h be even, let Q be the uniform law on half-sets of h slots, and write P for the XOR law of two independent Q draws. Write U for the uniform law on the even subgroup. For every even word w,
$
P(w) = \binom{h}{h/2}^{-2}\binom{|w|}{|w|/2}\binom{h-|w|}{(h-|w|)/2}.
$

**Exactly one signed repair per pair, with one hidden global parity bit.** Put R=2P-U. This is a genuine probability law. To see it, set h=2n, |w|=2j and c_j=binom(2j,j). The ratios c_{j+1}/c_j=4-2/(j+1) increase, so c_j c_{n-j} is minimized at the two central indices. For j=floor(n/2), the bounds c_n/c_j≤4^(n-j) and c_n/c_{n-j}≤4^j give P(w)/U(w)≥1/2 at the minimum, and hence everywhere.

Pair the B layers into m pairs. Pick an odd-cardinality subset S of the pairs uniformly. Independently for each pair given S, draw its XOR word from U if in S and R otherwise. Given that word, use the independent model conditioned on it, i.e. choose the first half-set uniformly among those intersecting the word in exactly half its weight and determine the second by XOR.

1. Every conditional single-layer marginal is Q, by coordinate exchangeability. Thus observing only one member of a pair reveals nothing about its U/R choice.
2. On any proper subset of pair indices, the U/R choices are independent fair bits. Averaging U and R gives P, so every fully observed pair in any proper layer subset has its original product law, independently across the fully observed pairs. Partially observed pairs contribute independent Q draws by item 1. This includes all B−1-layer marginals. It also covers m=1, where a proper layer subset observes no full pair.
3. Whatever S was drawn, at least one pair has uniform XOR. Pair words are independent conditional on S; uniform measure absorbs convolution on the even subgroup. The total XOR is therefore exactly uniform, with no pointwise or parity exception.

**The hidden interaction is a product.** Use P_0=Q^(2m) as the reference law on the layer tuple. If W_i is the i-th pair word and L(w)=U(w)/P(w), the constructed joint law has density
$
1-prod_{i=1}^m (1-L(W_i))
$
relative to P_0. Indeed, expand the product of the signed densities 1±(L−1); odd-plus conditioning kills every nonconstant proper product. Equivalently, in signed measures the change on the XOR is from P^{*m} by subtracting (P-U)^{*m}; the mixed convolution terms containing U combine to give U. At the layer level, integrating out *any layer* kills the product term: conditionally on its partner, the expectation of L equals 1 by transitivity of coordinate permutations. This identifies both the missing mode and the exact correction.

The Pearson divergence of the tuple law from P_0 is exactly [chi-square(U || P)]^m, by pair independence under P_0. Total correlation is therefore at most log(1+[chi-square(U || P)]^m). This is an explicit cost under the stronger B−1 independence constraint, not a claim of optimality under that constraint. Randomly permuting the pairing makes the layer law exchangeable without spoiling any constraint or increasing the divergence bound.

**Replay.** The companion program verifies every tuple weight, every omitted-layer marginal, and every full XOR mass in exact integer arithmetic for (h,B)=(4,4),(6,4),(4,6), or 207,952 tuples in total.

**Interpretation.** Any probe missing just one layer sees exactly the product model, even though the rare all-zero word and the entire output law have been corrected. In the earlier marked-interface language, the invisible direction is not merely a count that averaging happens to suppress: it is a tensor product of centered pair measurements and only the full collection can read it.
