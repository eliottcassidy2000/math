# Three midpoint folds beyond the Mersenne ladder

[Riemann's common-sign theorem](https://github.com/eliottcassidy2000/math/commit/4872cfc77333f8b8aa21b309edf86cad7105245a) keeps the two variants in the same sign chambers until their last layer. Allowing one earlier balanced fold gives smaller packing exponents at depths four and five: **11/8** and **4/3** for the respective constructed families, versus 3/2 and 7/5 for common-sign histories. The full unrestricted packing exponents are not determined here.

Here a balanced fold is a comparison whose signs are opposite in the two variants but whose resulting absolute outputs are equal. In the restricted mechanism studied here, all other comparisons have common signs. A nonzero displacement initially changes two adjacent gaps oppositely. Normalize the difference of the two variants by that displacement. It stays integral: a common-sign update is a signed first difference, and a balanced fold sets one output exactly to zero. Count only folds that remove a nonzero normalized variation. For exact latency d>=3:

- Two folds are sufficient and necessary when d+1 is a power of two.
- Exactly three folds are necessary and sufficient in this class when d+1 has exactly two one-bits.
- If d+1 has more than two one-bits, at least four folds are necessary in this class.

These are gate counts, not a general codimension theorem for arbitrary histories with unequal-output sign splits.

## What one early erasure can do

Use local exponents 0,...,t+1 for the affected comparison strip at time t. Without folds the parity variation at depth t is P_(t+1)(X)=(1+X)^(t+1) over the field of two elements. The outermost endpoints of any nonzero compact integer variation give two distinct nonzero unsuppressed comparisons one step later. Thus final erasure requires at least two folds in its last layer. If there are only two folds total, Pascal parity must have support two, which is precisely the [Mersenne case](https://github.com/eliottcassidy2000/math/commit/550ed16212a38f771347b293240b9494a28bb1c7).

With at most three folds, an earlier fold at time u<d can remove an even variation (invisible modulo two, so the final parity condition is unchanged), or an odd one at an active tap a of P_(u+1). Put n=d+1, l=d-u, m=u+1=n-l. Two remaining final folds require the polynomial

    P_n(X) + X^a P_l(X)

to have exactly two monomials (it always has even weight and endpoints cannot both cancel). If 0<a<m, its endpoints 0,n both survive. Then P_n+1+X^n=X^a P_l. If n is a power of two the left side is zero, impossible. Otherwise its multiplicity at X=1 is the largest power of two dividing n, so that must be l. The right side thus has two terms, forcing popcount(n)=2. The two interior terms of P_n then have exponents l and n-l. Their distance is l only when n=3l, making a=l and m=2l; but a is not an active tap of P_m, contradiction.

It remains that a is 0 or m; reflection exchanges them. With a=0 the support is the symmetric difference of the submask sets of n and l. The two sizes and their intersection size are powers of two (the intersection is the submask set of n AND l). A difference of size two forces either both sizes two, or sizes four and two with the smaller set contained in the larger. A size-four P_l cannot contain P_n since n>l. Hence popcount(n)<=2. When it equals two, l must be one of the two constituent powers of two.

## Realizing three folds over the integers

Let n=m+l with m>l powers of two, m>=4, and use u=m-1. Follow the signed pulse construction through u-1 common layers: (1,-1) goes to (1,2,1), then (1,1,1,1), and thereafter binary Pascal. The raw variation at the u-th comparison has only two unit endpoints, separated by m. Erase the left one by a balanced fold and preserve the right one by a common-sign comparison.

The single remaining unit pulse now has l layers to go. Use common signs to realize its binary Pascal evolution. At the final comparison it has just two unit endpoints, since l is a power of two, and erase both by balanced folds. This specifies a strict integer comparison history as follows. The width-l guarded cone around the surviving pulse is disjoint from the early erased position, because m>l. Build a positive midpoint there by setting its final pre-absolute comparisons to zero at the two endpoints and integrating its desired signed comparisons backwards with large positive offsets. In the depth-u midpoint row put value one at the erased position, and use the just-constructed midpoint on the disjoint late cone. Rebuild the row above with a signed midpoint comparison of zero at the early fold, and integrate the other early signs backwards with large offsets. The two raw midpoint perturbations are then integer tapes with a two-unit central point displacement and common parity. The indicated sign conditions are open relative to exactly three imposed midpoint equations. The later two equations do not read the early folded site, so using the common signs on their ancestor cones is legitimate.

The construction was replayed over the integers at depths 4,5,8,9,11,17,19,23. For example at depth 4 swap the central pair (1801,799) to (1799,801) in

    100,300,600,1100,1801,799,1400,1500,2000,3000.

The only opposite signs occur at layer 3 index 1 and layer 4 indices 4,5 (zero-based). A depth-five example is

    100,200,400,800,1500,2501,1099,2000,2200,2800,3997,6091,

with central pair changed to (2499,1101). Its sign splits occur at layer 3 index 2 and layer 5 indices 4,6.

## Packing at depths four and five

Write the original point sites first in order, then the alternate central point, inserting that alternate immediately after the original central point in the coefficient vectors below. In these coordinates the three zero comparison equations have rows

    d=4:
    0 2 -8 12 -8 1 1 0 0 0 0 0
    0 0 0 0 -2 1 1 4 -8 6 -2 0
    0 0 0 0 0 -1 -1 6 -8 8 -6 2

    d=5:
    0 0 2 -8 12 -8 1 1 0 0 0 0 0 0
    0 0 0 0 2 -8 1 1 16 -18 8 -2 0 0
    0 0 0 0 0 0 -1 -1 4 2 -12 14 -8 2

The alternate is adjacent to the original in the column order (all the other columns follow the original point order). The rows come from the signed comparison forms in the witnesses, splitting the midpoint point coefficient equally between the two alternatives and clearing a factor of two. The rank of a marked subset I is |I|-3+rank of the complementary columns of A. Exact enumeration of all 4,095 and 16,383 nonempty subsets, respectively, gives maxima 11/8 and 12/9, after dropping the unused first one or two guard sites. Scaling the lattice at the finitely many small primes and applying the [affine rank-density theorem](https://github.com/eliottcassidy2000/math/commit/69678e5b5b653a6c15bc7d807795902366b3bc3d) gives the stated sharp exponents for these open families. The padding sites cannot falsely improve the exponent: the densest projected subbank, not the ambient site count, controls it.

The new operation is a time-dependent fold budget on a Pascal pulse. One early boundary erasure removes exactly one dyadic component. This accounts for the two-bit condition and shows how an earlier sign split can beat a common-sign history without assuming arbitrary unconstrained cancellations.
