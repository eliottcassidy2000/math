# One-swap extraction loses a positive fraction in long two-end Lucas bands

The [ten-site counterexample](https://github.com/eliottcassidy2000/math/commit/af9fd5a3b90cf0cad527fa42f0a9660920c24cac) shows a single isolated minority word in a length-two band. This obstruction occupies a positive fraction of carefully chosen large Hamming shells, already for every fixed interval length a≥2. Use the [fairness shell bound](https://github.com/eliottcassidy2000/abstract-structures/blob/db37aab2c0fbbe9c150c9459822495b9d5886664/abstract-concepts/exchangeable-apex-rejection-hamming-shells.md) to distinguish a one-swap matching from unrestricted pairing.

**Theorem.** Fix a≥2 and take n=a+2^r, r sufficiently large. The Lucas start indices are 0 and 2^r, so the apex is the XOR of the two disjoint end-block ANDs. There is a weight w=w(n), with w/n→ρ=2^(-1/a), such that H=0 is the strict minority. In that shell any rule which matches opposite colors using one transposition loses at least
`(p_a+o(1)) binom(n,w)`
pairs relative to unrestricted equal-weight pairing, where
`p_a=(1−ρ^a−a(1−ρ)ρ^(a−1))²>0.`
For a=2 this equals (1−1/√2)^4, about 0.00736. The loss bound concerns that one shell, not a fixed θ weighting of the full experiment.

**Why the zero side is the minority.** On the uniform weight-w shell let q be the probability the first end block is full, and q' the conditional probability the second one is full given the first is full. In falling factorial notation q=(w)_a/(n)_a and q'=(w−a)_a/(n−a)_a. Choose the least w with q≥1/2. Consecutive values of q differ by O_a(1/n) and w/n→ρ. For this w, q−q' is at least c_a/n for a positive constant: each fraction in the product for q' is smaller than the corresponding one for q, and already the first factors differ by a(n−w)/(n(n−a)); all remaining factors stay bounded away from zero. Hence
`Pr(H=1)=2q(1−q')=1/2−2(q−1/2)²+2q(q−q')>1/2`
for sufficiently large n. The negative correlation of the two block-full events beats the rounding of w.

**Why the loss is large.** Every word with at most a−2 ones in *both* end blocks has H=0 and has no one-transposition neighbor of color 1, since a transposition changes the occupation of each block by at most one. A fixed set of 2a marked sites in a uniform weight-w word converges to independent Bernoulli(ρ) bits (the probability of any prescribed pattern is a falling-factorial ratio). Thus the displayed fraction p_a of the entire shell consists of isolated minority words. An unrestricted matching pairs every minority word, so losing these vertices loses at least the same number of pairs. This applies to adaptive selection of the transposition as well as predetermined swaps.

The same source function shows why purely local Hamming geometry is not enough: a shell count certifies the fair rejection optimum only once arbitrary same-weight pairs are allowed. This neither prices the AMM deadline rule nor makes an assumption of independence on actual prime-derived marks.

## A general radius budget

With a budget of l transpositions, the same isolated-minority lower bound applies to every 1≤l<a: a word is isolated if both end blocks have at most a−l−1 ones. Replace p_a by [Pr(Binomial(a,ρ)≤a−l−1)]². Thus every budget strictly smaller than a loses a positive fraction of the selected shell, and radius at least a is necessary for attaining the shell optimum.

Conversely radius 2a−1 always attains the unrestricted shell optimum in these two-end bands, at every weight. A type records the two end-block counts (i,j); the middle count is w−i−j. Given a cold and hot type, align their sets of ones to be nested separately in each of the three blocks. The resulting distance in transpositions is max of the sum of positive end-count changes and the absolute sum of negative end-count changes. It is at most 2a−1 unless both ends change from entirely empty to entirely full, or vice versa; these two types are both cold. Thus every opposite type pair has at least one allowed edge. Permuting within the three blocks acts transitively on each type, so such a type-pair graph is biregular. For each cold/hot type pair route a fraction of the desired matching mass uniformly over its edges, making each vertex carry the same fractional load as others of its type. A complete transportation between the type supplies exists up to the smaller total side; the bipartite matching polytope is integral, so a real matching attains this mass. The exact minimum radius between a and 2a−1 is not claimed here.

## The exact radius-a matching reduces to prefix inequalities

For a hot type exactly one end is full; call the other count k∈{0,…,a−1}. For a cold type with neither full, write s=i+j for the total at the ends. Then a radius-a edge is possible between the types **iff k≤s**. To see this, filling the first end changes its count by a−i. If the other end count also increases, the distance is a−i+k−j and is at most a iff k≤i+j. If it decreases, the distance is max(a−i,j−k)≤a, and k≤s holds automatically. Interchanging ends leaves the same criterion. A cold both-full type connects to all hot types, so place it after all other cold types in threshold order.

Let C_{≤k} be the total number of cold words whose two nonfull end counts sum to ≤k and H_{≤k} the number of hot words with other end count ≤k. Let C,H be total sizes. Then the exact maximum number of radius-a pairs is
`min(C,H, min_{0≤k≤a−1}(C−C_{≤k}+H_{≤k}))`.
For the abstract complete type-level network, the minimum cut either separates a whole side or is one of these prefix cuts because neighborhoods are nested. Lift every feasible type flow uniformly onto the biregular allowed edges as in the radius upper bound, then use integral bipartite matching. All type sizes are products of three binomial coefficients, so this is a small exact test for the sharp lower radius a. Radius-a saturation is not assumed for every shell.

## Sharp result: radius a always reaches the unrestricted optimum

Let g=n−2a be the number of middle sites. In the threshold order above, the cold mass at s≤a−1 is c_s=binom(2a,s) binom(g,w−s), while the hot mass at s is h_s=2 binom(a,s) binom(g,w−a−s). All additional cold types may be placed above a−1, since their neighborhood is the complete hot side. The supports among s≤a−1 start no earlier on the cold side and end no earlier on the cold side. More explicitly each is the intersection of [0,a−1] with [w−g,w] for cold and [w−a−g,w−a] for hot; if one intersection is empty the same left/right ordering holds whenever both total masses are nonzero.

On the overlap c_s/h_s is nondecreasing in s. The first factor binom(2a,s)/[2 binom(a,s)] increases by a step ratio (2a−s)/(a−s). For the second factor, set t=w−s: binom(g,t)/binom(g,t−a)=Π_(j=0)^(a−1)(g−t+j+1)/(t−j), decreasing in t and hence increasing in s. Therefore the normalized cold index distribution is stochastically no earlier than the normalized hot one: c_s/C−h_s/H changes sign at most once, from minus to plus. This proves C_{≤k}/C≤H_{≤k}/H for every prefix (if a total is zero, no matching is needed).

If C≤H, every cold prefix has mass at most the corresponding hot prefix. If H≤C, every cold tail has mass at least the corresponding hot tail. Either way, every prefix cut in the preceding formula has capacity at least min(C,H). So **radius a always suffices**, and the isolated-minority construction shows it is a sharp universal budget for each a. This applies to any two disjoint same-length end blocks with an arbitrary number of unused middle marks; the Lucas condition is only needed to say that this geometry occurs in the original family.
