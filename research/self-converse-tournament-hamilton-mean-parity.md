# A parity-dependent Hamilton mean for self-converse tournaments

Let μ_n=n!/2^(n−1). On the uniform **unlabeled self-converse** classes of order n,
```
E[H]/μ_n = 1 + (1+1_{n odd})/n + O(n^−2).
```
The sign and the odd doubling arise from two different marked events: a pair of matching two-edge runs, and a single two-edge run reversed around the fixed vertex. This concerns the number of all Hamilton paths, not only paths fixed by the converse action.

## First compute the fixed-involution model

Let J_n=n!/(2^floor(n/2) floor(n/2)!) be the number of involutions made of pairs with at most one fixed point. Take a uniform tournament admitting a specified such involution as an anti-automorphism. Each orbit of physical edges carries one independent fair orientation choice. Averaging over path orders conjugates the specified involution into a uniform matching (and one fixed position in odd order) on positions 1,...,n.

For any matching, an adjacent path edge whose image is itself causes no correction. If two distinct path edges are paired by the involution, the factor relative to independent choices is 1+σ, where σ=+1 for a reversed positional image (consistent anti-orientation), and −1 otherwise. Expand the product of these factors. In a selected term the selected adjacent edges form disjoint runs along the path, and the involution permutes the runs isometrically. Runs exchanged in pairs must have the same length ℓ; their two identification directions contribute signs 1 and (−1)^ℓ. These cancel for odd ℓ, and give two positive choices for even ℓ. A self-mapped run must reverse, and may only have an even edge length: an odd length would have a fixed central edge, not one of the paired edges selected in the expansion. A reversed even run requires the global fixed point, so only one such run is possible, and only at odd n.

Here is an exact finite sum for the ratio in this model. Choose p_a≥0 exchanged pairs of runs of edge length 2a for each a≥1, and optionally one self-mapped run of length 2b, b≥1 (set e=1 if present, e=0 otherwise). Put P=Σp_a, r=2P+e, w=Σ(2a+1)p_a+eb, and v=2w+e. Sum over v≤n, with the self-run allowed only at odd n:
```
ratio = Σ (n−v+r)_r · J_(n−v)/J_n · 1/(Π_a p_a!).
```
Here (x)_r is falling factorial. To verify the count, arrange the run length multiset in order and choose nonnegative lengths for the leftover position gaps; the latter contributes binom(n−v+r,r). Pair equal lengths and choose each pair's relative orientation (two options), designating the self-run if present. The multiset and pairing factors combine to r!/Π p_a!. Each prescribed involution on the used v sites has exactly J_(n−v) completions.

For the empty choice the contribution is 1. Set d=w+e−r=w−2P. Exactly two patterns have d=1: one exchanged pair of length-two runs, and (odd n only) the self-reversed length-two run. The first contributes 2 binom(n−4,2) divided by (n−1)(n−3)(n−5) for even n or n(n−2)(n−4) for odd n; both are 1/n+O(n^−2). The second contributes (n−2)/(n(n−2))=1/n.

For the tail, J_n/J_(n−v) is a decreasing product of w+e integers spaced by two, starting at n−1 (even) or n (odd). The first r factors dominate the placement falling factorial termwise: v≥2r for all nonempty patterns, and the difference is smallest at the last term. The remaining d factors are each ≥n/2−1 if w≤n/4. In general they have product at least d!, since they are distinct positive integers. Also w≤3d and the number of patterns with fixed d is at most C^d for an absolute C (count integer compositions of w and mark at most one self-run). These facts sum the d≥2 remainder to O(n^−2): use the n/2−1 bound for w≤n/4, and the factorial bound for d>n/12.

## From one anti-involution to the unlabeled mean

A self-converse isomorphism class has n!/|Aut| labelings and exactly |Aut| anti-automorphisms per labeling. Summing over all permutations that reverse orientation therefore counts each unlabeled class exactly n! times, even when weighted by H. For background on self-converse structure see [Eplett, Self-Converse Tournaments](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/selfconverse-tournaments/ED7BC2A1F6FF2D7F31547D771CE69B80).

All compatible reversing permutations have at most one fixed vertex and their other vertex cycles have length 2 mod 4. Indeed an odd cycle of length >1 has an odd orbit of neighboring edges with no endpoint interchange, which is impossible; a cycle of length divisible by four likewise fails on opposite endpoints. Every non-involution thus has at least six long-cycle vertices. If there are s of them, replace each long cycle by transpositions on the same support. Between different cycles whenever a long cycle is involved, each physical edge orbit has length at least six, whereas for the involution cross orbits have length two. Inside a single long cycle of length L the old orbit count is L/2 while the replacement has L²/4. Thus the non-involution loses at least one third of the number of physical edges touching the long support, i.e. s(2n−s−1)/6, relative to the common involution orbit count K=(binom(n,2)+floor(n/2))/2. Any compatible permutation allows at most two orientations per physical edge orbit.

Relative to the J_n permutations in the main type, the number of choices with s long vertices is at most n^s, by selecting and permuting that set and choosing the remaining involution. Summing n^s·2^(−s(2n−s−1)/6) over s≥6 is O(n^12 2^(−2n)): handle 6≤s<12 separately and use s(n−1)/6 for s≥12. Even after weighting by H≤n!, the error relative to μ_n times the main contribution is exponentially small. This proves the parity expansion for uniform unlabeled classes and also gives
```
Σ_{self-converse classes} H = [J_n 2^K/n!] μ_n [1+(1+1_{n odd})/n+O(n^−2)].
```

## Small exact check

Enumerate matchings on the path positions and compute each nonzero relative weight as 2^(number of paired distinct edge orbits), discarding matchings where a paired edge maps to the same positional direction. At n=2,...,10 the numerator totals are 1,4,3,19,17,130,117,1135,1037; the corresponding J_n are 1,3,3,15,15,105,105,945,945.

## The second-order parity split

The same tail bound with d≥3 makes the remainder O(n^−3). The d=1 exchanged-pair term simplifies to (n−4)/[(n−1)(n−3)] for even n and (n−5)/[n(n−2)] for odd n. Their second coefficients are 0 and −3. The self term at odd n is exactly 1/n. At d=2 the two exchanged pairs contribute 1/(2n²)+O(n^−3) in either parity. Odd order adds two more terms, each 1/n²+O(n^−3): one four-edge self-run, or a two-edge self-run and an exchanged pair. Thus the sharpened class means are
```
even: 1 + 1/n + 1/(2n²) + O(n^−3),
odd:  1 + 2/n − 1/(2n²) + O(n^−3),
```
in units of μ_n. The same second-order factor applies to the unnormalized self-converse sum displayed above.
