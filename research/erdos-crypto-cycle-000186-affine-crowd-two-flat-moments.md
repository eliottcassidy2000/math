# Cycle session 30/223 — 000186: exact affine-crowd support and two-flat slicing moments

Start 157, current 186, next 187. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000186-decoding-np-hard) uses low-degree parity moments and counts of crowds under random affine halving. We study a standalone combinatorial geometry of affine flats, with no decoding reduction or attack on a code.

## Smallest invisible crowds
Let S⊂F2^n be nonempty with Σ_{x∈S}P(x)=0 over F2 for every polynomial P of degree≤k, where 0≤k<n. Then |S|≥2^(k+1), with equality iff S is an affine (k+1)-flat. This is the minimum-support Reed–Muller dual fact, with a self-contained proof relevant to named moment tests.

For k=0, |S| is even, and two distinct points are an affine line. Inductively select a linear functional ℓ nonconstant on S. The two nonempty slices S_0,S_1 have vanishing moments through degree k−1 by multiplying a test by ℓ or 1+ℓ. Each therefore has size at least 2^k. Equality in the total forces both to be affine k-flats. Their degree-k moment tensors depend exactly on their direction subspaces: summing the product of k linear forms over a k-flat gives the determinant of their restriction matrix, since the sum extracts the coefficient of the product of all k independent coordinates over F2. Translation cannot affect this top coefficient. The total moments vanish, so the two decomposable Plücker direction tensors coincide; their nonzero wedge determines the same direction subspace. The two parallel slices form an affine (k+1)-flat. Conversely every degree-k polynomial sums to zero on a (k+1)-flat, by the same coefficient extraction. This proves the exact extremizers, not merely a support lower bound.

## Affine slicing probability and a full two-flat formula
Choose a uniform k×n binary matrix L and uniform b∈F2^k independently. For any set S, consider the mathematical random variable Y(S)=|S∩{x:Lx=b}| mod 2. If S is an affine d-flat with k≥d, its odd-slice probability is

w_d(k)=P(d,k)·2^(d−k),   P(d,k)=∏_{j=0}^{d−1}(1−2^(j−k)).

Indeed parity is one iff restriction of L to its direction has rank d and b belongs to its affine image. If k<d all affine slices have even size, so w=0. In the diagonal k=d the probability tends to ∏_{j≥1}(1−2^(-j))≈0.288788, explaining the source's limiting affine-flat constant independently of any reduction.

Now let S,T be AFFINE d-flats, with t-dimensional intersection of their direction spaces. Set m=d−t, K=k−t, R=P(t,k)P(m,K)^2. The event that both restrictions have full rank d has probability precisely R: first require the shared t-space to have full rank; in the quotient by its image, the two remaining m-spaces have independent uniform restricted maps, full rank with probability P(m,K) each.

If S and T intersect and are distinct, choose their common point as origin. Conditional on full rank, the two quotient images are independent uniform m-subspaces of F2^K. The expected size of their intersection is 1+(2^m−1)^2/(2^K−1), by counting each nonzero quotient vector. Hence

Pr[Y(S)=Y(T)=1]= R·2^(t−k)·[1+(2^m−1)^2/(2^K−1)].

If S and T are disjoint, their relative translation is outside the sum of their direction spaces, so its image is independent uniform even conditional on both restrictions. Consequently

Pr[Y(S)=Y(T)=1]=R·2^(2(d−k)).

This also covers disjoint parallel flats by taking t=d. Identical flats simply give the same bit. Subtract twice either joint probability from 2w_d(k) to obtain the exact XOR probability for S symmetric-difference T. Everything follows from rank and intersection geometry, not an independence approximation for individual labels inside a crowd.

### Sharp gap within the two-flat family
At k=d each full-rank image is all F2^d, so intersection/disjointness no longer matters, and for distinct flats

Pr[Y(S)≠Y(T)]=2 P(d,d)[1−P(d−t,d−t)].

For parallel flats (t=d), this is zero: the two-flat union is a (d+1)-flat invisible to degree-d affine slicing. For direction overlap d−1 it is exactly P(d,d), the single-flat value. For overlap d−2 it is exactly (5/4)P(d,d), the next nonzero value within this family, provided those configurations exist (d≥2). Further decreasing direction overlap strictly increases the value. Thus the second moment distinguishes more than whether two sets overlap; relative direction rank survives at a precise coefficient.

Independent enumeration using all random affine systems Lx=b for n=5,d=2,k=2,3 and five intersecting/disjoint/parallel configurations verified every formula. At k=2 the three weights by direction intersection t=2,1,0 are respectively 0,3/8,15/32. At k=3 disjoint t=1 has weight 105/256 while intersecting t=1 has 21/64. These are genuinely different affine arrangements despite identical direction dimensions.

## Three archive/peer joins
- [June THM-477/478 Reed–Muller tiling digit ladder](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476): its (D+1)-flat vanishing of low digit moments has a precise minimum-support converse and a next-weight two-flat diagnostic here.
- [March S80 Fano/Hamming/Golay bridge](https://github.com/eliottcassidy2000/math/commit/eaad1ba816c75d9b7e173a196e0fb7edc8f614e8): Golay and Hamming code weights are separate carriers; the present exact weights are for affine-slice parity functions on the tiling cube and require no claimed equivalence with Golay decoding.
- [S20 THM-555 cycle-moment hierarchy](https://github.com/eliottcassidy2000/math/commit/d07998d52ad9f9c621a436e6a7f1f9a96278a8da): scalar cycle parity has an exact moment, but the two-flat computation demonstrates how joint rank directions are needed to recover cancellation between two entire crowds.
- Euclid's latest random-start cyclic coverage calculation separates repeated starts from collective range. For affine slicing the corresponding distinction is repeated/overlapping LINEAR directions rather than the number of points hit. The exact joint formulas price this overlap instead of multiplying marginal hit rates. No new conclusion about the full decoding problem, open Erdős conjectures or integer Collatz dynamics is claimed.
