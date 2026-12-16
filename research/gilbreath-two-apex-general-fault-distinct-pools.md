# Two adjacent apices: exact distinct-interval cost for arbitrary faults

The [one-error two-apex bank](https://github.com/eliottcassidy2000/math/blob/9e960092ed7e27bb2559abe63be65de57cdbbd7f/research/gilbreath-two-apex-distinct-interval-one-error-bank.md) extends to arbitrary erroneous and erased reports per row. Let d=2e+s+1≥2. Work in the same fixed, row-local, independent-register model. This is not a prime height bound.

For any vector target with zero total coefficient and k≥2 charged addresses among L, the exact minimum number of **distinct** intervals is ceil(kd/2) for d<k and kd−k(k−1)/2 for k≤d≤L−1. It is impossible for d≥L. The cut criterion holds for any vector coefficient, by the same translation and value-class proof as in the one-error note.

The charged singleton lower bounds are identical to the [even scalar case](https://github.com/eliottcassidy2000/math/blob/46f3ba2855321a040c77b9bb361053bab8feb6f5/research/gilbreath-overlap-error-correcting-coefficient-cuts.md). The construction for k≤d is the same clique plus common neutral vertices. For d<k, use the d-regular circular graph when d is even or k is even. The only new case has k,d odd, so k≥d+2. Start on k−1 addresses with the d-regular circular graph including the antipodal perfect matching. Subdivide (d−1)/2 disjoint matching edges through the *same* new address, and join that address to an old vertex not incident to the subdivided edges. This uses distinct edges, adds (d+1)/2 edges in total, and the new vertex has degree d. A cut separating two old vertices cannot lose any of its old crossing paths by subdivision. Every other nontrivial cut is the new singleton or its complement, which has degree d. The new bank achieves ceil(kd/2).

## Adjacent bulk apices at depth 2^r

In the notation of the prior paper, for row 1≤n≤2^r the charged address set is B_n∪(1+B_n), where B_n is the set of binary submasks of n. Put p=popcount(n) and t=the number of final 1 bits of n. The exact size is
`k(n)=2^p+2^(p−t)`.
To see this, x∈B_n∩(1+B_n) iff x and x−1 are both in B_n. If j=v₂(x), this requires j<t, and there are 2^(p−j−1) possibilities at that j. Summing gives intersection size 2^p−2^(p−t).

The unpadded last overlap row (n=1) has only three prefix addresses. Extend the seed by exactly max(0,d−2) sites on the right so that each row has at least d+1 available addresses. These sites are neutral and do not change either target. This is necessary already at n=1 and sufficient uniformly for the other rows.

The total minimum is
`d(3·3^r+5)/4 + (d mod 2)·r/2 + Σ_{k(n)≤d} [ k(n)(d−k(n)+1)−(d k(n) mod 2) ] / 2.`
The first two terms are the sum of ceil(dk(n)/2): the prior binary count gives Σk=(3·3^r+5)/2, and odd k occurs exactly when n=2^j−1, so there are r odd rows. The last term is precisely the correction when the charge support is too small to realize degree d without borrowing neutral addresses. At d=3 the only correction is the k=3 row, by one extra report, reproducing the one-error depth-eight count 67.
