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
