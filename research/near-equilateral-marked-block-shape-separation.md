# A near-equilateral placement with a certified gap for ordered block shapes

The [scalene inverse](https://github.com/eliottcassidy2000/math/blob/d1c627fa024f4d7af08f34b58e34ac3d08ff778a/research/marked_matrix_scalene_curve_recovers_block_shapes_20261213.md) encodes both dimensions of a block into one integer. In the same reliability model there is a different placement: arbitrarily near equilateral, with explicit **polynomial separation of the individual shape coordinates**, without prime factorization. The full inverse still has a separate moment-conditioning cost.

Fix known inner width j and retained area S≥2. Put L=ceil(log₂(2S)), delta=1/(12 S L), and use sides (2/3−delta, 2/3+delta, 2/3) with half-perimeter 1. With C₀=(2/3)log₂ j+log₂ S, the coordinate for shape (u,v) has
```
X−C₀ = −(1/3) log₂ A − delta log₂(u/v),   A=uv≤S.
```
Thus area gives the coarse address and a ratio gives the ordered dimensions within that address.

**Separation.** For different integer areas, the coarse terms differ by at least 1/(3 S ln 2), while the ratio terms differ by at most 2 delta log₂ S≤1/(6S). Different areas therefore keep their original order with gap at least 1/(6S). For the same area, write u/u'=b/a in lowest terms, with b>a; equality of areas gives v'/v=b/a. In fact u=g b, u'=g a, v=h a, v'=h b, so ab≤S. Hence a≤sqrt(S), and ln(b/a)≥1/(a+1). The two coordinates differ by at least g_S=2 delta/(sqrt(S)+1). This lower bound works across all distinct shapes, since it is smaller than the different-area bound. A resolved coordinate can be decoded by first finding its area band and then searching the divisors of that area. This recovers the ordered widths and, from the atom mass, their multiplicity. It does not read block addresses.

The scale g_S = Theta(S^(-3/2)/log S) is sharp, up to absolute constants, for this placement: the two shapes (m,m+1) and (m+1,m), with m maximal such that m(m+1)≤S, have the same area and gap 2 delta log₂(1+1/m). The order of the chosen tilt is also sharp if all shapes must preserve the ordering by area: (A,1) and (1,A+1) tie when delta=log₂((A+1)/A)/(3 log₂(A(A+1))), which is Theta(1/(S log S)) at A=S−1. This is a restriction of the area-first decoding design, not an optimality claim among arbitrary tilted encodings.

## A uniform noise certificate on the finite model

Suppose each candidate mask has at most K distinct ordered shapes and the same known S and j. Let h=1/(2K) and sample the conjugate at 1/(1+lambda_l)=l h for l=1,...,2K−1. As in the [exact inverse](https://github.com/eliottcassidy2000/math/commit/d1c627fa024f4d7af08f34b58e34ac3d08ff778a), exponentiating gives moments of nodes z=2^[h(X−C₀)] in [S^(−h),1]. By the mean-value theorem the nodes have minimum spacing at least d=h ln(2) S^(−h) g_S.

Two distinct candidate masks differ in mass by at least 1/S at some node z₀, since masses are integer multiples of the block area divided by S. Let J≤2K be the number of nodes in the union and test the signed measure against q(z)=prod_{other nodes z_i}(z−z_i). Only z₀ contributes, and |q(z₀)|≥d^(J−1). The sum of absolute coefficients of q is at most 2^(J−1). Since the total mass difference is zero, at least one of the sampled moments differs by at least (d/2)^(2K−1)/S. This gives explicit separation of the finite candidate curves as well: if two original curves differ uniformly by at most epsilon, their conjugates differ by at most epsilon, and each normalized exponential moment differs by at most ln(2) epsilon (both normalized moments are at most one). Consequently a uniformly accurate recovered curve identifies the integer histogram uniquely whenever its error is less than half the implied pairwise separation (d/2)^(2K−1)/(S ln 2). This is a conservative conditioning guarantee for fixed K; it is not uniform polynomial stability as K grows or an efficient inverse from a sparse set of arbitrary original-curve samples.

The mark retained here is a ratio within a discrete area fiber, not a new cut rank. The placement has no bearing on the need for a separate complex certificate or a global descent argument.
