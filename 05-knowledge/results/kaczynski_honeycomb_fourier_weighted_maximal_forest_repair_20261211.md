# Two Fourier modes recover the unsigned optimal honeycomb forest on every odd cover

The [three-partition Pfaffian](hadamard_honeycomb_pfaffian_three_root_partitions_20261211.md) reads the largest **nonzero unweighted signed** census, whose order need not be the unsigned forest maximum. Example: on G=(Z/3)^2, its rank is 2, hence that reader reaches just one star; an optimal one-sided forest has four. The following replacement uses at most two complex Fourier rows on any odd cover and can be made positive and arbitrarily close to constant using the real span of those rows and their conjugates.

Write (K(w)=\sum_{i\in G}w(i)(u_i v_i^T-v_i u_i^T)), using the paired star incidences. Let θ be a character **separating the three offsets**: θ(x), θ(y), and θ(y−x) are all different from 1. For the pure weight θ^(-1), on the Fourier bilinear frame the only entry paired with χ is ψ=θχ^(-1). This entry is nonzero except precisely for
```
             χ=1, χ=θ, or χ²=θ .
```
Thus the rank is (N-2-\#\{χ:χ²=θ\}). In particular on an even cover with a separating nonsquare θ, a single Fourier row certifies optimal rank N−2.

## Why the zero list is exact

For a matched pair, on writing (u=χ(-x), v=χ(-y), u'=ψ(-x), v'=ψ(-y)), the entry is proportional to ((u−1)(v'−1)−(v−1)(u'−1)). If all four coordinates differ from 1, equality requires the two chord ratios to be the same. The phase of ((u−1)/(v−1)), squared after normalization to unit modulus, is u/v. Thus (u/v=u'/v'=r). The separation on y−x shows (r\ne1). The map (v\mapsto(rv−1)/(v−1)) is injective, so v=v' and u=u'. Since x,y generate G, this is χ=ψ. If one coordinate is 1 and its entire pair is not (1,1), vanishing would force the corresponding primed coordinate to be 1 also, contrary to separation on x or y. The two constant-character exceptions are automatic.

## A two-row repair on odd groups

There is a separating θ on every nondegenerate odd cover: its dual cannot be the union of the three annihilators, since each proper subgroup has at most N/3 elements and their pairwise intersections contain the identity. Now θ has a unique square root τ. The weight θ^(-1) has exactly three missing modes, 1, θ, τ. Add a small scalar multiple of the weight (θτ)^(-1). It couples θ and τ with a nonzero entry: their vectors are
```
 ((τ(-x)−1)(τ(-x)+1), (τ(-y)−1)(τ(-y)+1))
 and (τ(-x)−1, τ(-y)−1),
```
whose determinant is nonzero because τ separates whenever θ does. Delete the permanently zero constant mode. On the remaining rows the Pfaffian has a nonzero linear coefficient in the second weight: to first order the two old zero rows must pair with one another, and the other block is nonsingular. Therefore sufficiently small nonzero scalar coefficients give full quotient rank N−1. Expanding in whole pairs certifies an actual set of (N−1)/2 stars, hence a one-sided residual tree.

The method gives a positive near-uniform repair as well. A maximum minor is a nonzero polynomial on the complex span of the used frequencies, their conjugates and the constant. The corresponding real span of sines, cosines and the constant complexifies to that span. The polynomial cannot vanish on any open subset of this real parameter space, in particular a neighborhood of the constant weight 1 consisting of strictly positive weights. This is a certificate of existence, not a count or a prescription of a single universal phase.

A numerical replay of the pure-row zero list checked all 127,118 separating (width, shift, frequency) triples in cyclic widths 3–75. The proofs do not require this replay. The unweighted formula remains unchanged: suppressing cancellation there requires an added mode, and the signed root distribution of the unweighted reader should not be identified with an unsigned optimal-switch distribution.
