# Full labeled forest overlap: one radial deletion and a diffuse standard factor

2026-12-22. Same restricted subdouble retirement boards A=U_j square K2, B=X_(j+1). Completes the deletion-determinant target of [Weil's single parent discriminator](https://github.com/eliottcassidy2000/math/blob/0760b484d629dc9d1f682045551f37effc34ba20/research/weil-erdos600-single-origin-parent-separates-root-indistinguishability.md). The observations in this note include all oriented forest edges and roots, not just root sets.

**Theorem.** For fixed theta>0 and z=theta*j/2^(j-1), write Z_G=det(L_G+zI) and C=A intersection B on the aligned labels. Then

    Z_C/Z_B ~ e^(-1)/j,
    1-TV(full rooted forest A, full rooted forest B)
        ~ [e^(-5)/(4j)] * (2theta+1)/(2theta+3).

The first estimate actually holds for every z=o(1), z>0. The second uses the established sorted spectral order and [the partition-ratio crossover](https://github.com/eliottcassidy2000/math/blob/6ed8d737af24d9c55ab497650b89c9b39d84c5a8/research/erdos600-subdouble-rooted-forest-mass-crossover.md). At theta=1 the leading deficit constant is 0.001010692..., compared with 1/2 for the single origin-parent test. This is a substantial constant improvement, not an extra power of j.

## Exact deleted-edge carrier

Use the aligned labels in the parent theorem: A origins o0,o1 are B's extra singleton on left and right, respectively; common nonempty base supports S and last bits b. B contains exactly j edges absent from A: the star from o0 to left layer-one singleton-base vertices v_i, i=1..j. All remaining B edges occur in A, including matching at the layer-zero singletons, padding edges on nonempty base supports, the edge o0-o1, and o1 to right layer-one singletons. Thus C is literally B with that star deleted. It remains connected; o0 is a leaf attached to o1.

Let U have columns u_i=e_(o0)-e_(v_i). Then L_B=L_C+UU^T. All matrices shifted by z are positive definite. The determinant lemma gives

    Z_C/Z_B = det(I-U^T (L_B+zI)^(-1) U).

The j by j transfer matrix here is invariant under the full permutation group S_j. It has one radial eigenvalue mu_rad and a repeated standard eigenvalue mu_std of multiplicity j-1. We evaluate them separately, avoiding a large global determinant.

## Standard factor: e^(-1)

For any real unit vector a=(a_i) with sum zero, U a=-sum_i a_i e_(v_i), itself of norm one in the standard representation. Let nu be its spectral measure for L_B. Then mu_std=int (lambda+z)^(-1) dnu(lambda).

There is no constant or soft odd eigenvector in this standard representation. All its eigenvalues are >=1: restrict to the two punctured cube shores, where the mean-zero gap is >=1 (extend by zero at the deleted origin and subtract its degree correction from the full-cube gap 2); seam edges add nonnegative energy.

The graph B is (j+1)-regular: each singleton loses the deleted-origin edge and gains a matching seam edge. Write L_B=(j+1)I-A_B. The vector U a is supported on cube level two. Between levels w and w+1 of an n-cube (n=j+1), the adjacency operator norm is at most sqrt((w+1)(n-w)), by the maximum row/column degree bound. For bounded w these are O(sqrt(j)); puncturing cannot increase them; the singleton matching has norm 1. One or two adjacency applications to the unit level-two vector remain in levels <=4, and therefore

    int (lambda-j)^2 dnu = O(j),
    int (lambda-j)^4 dnu = O(j²).

In particular nu(lambda<j/2)=O(j^(-2)). On lambda>=j/2, |j/(lambda+z)-1| <= 2(|lambda-j|+z)/j. On the exceptional tail the lower spectral bound gives j/(lambda+z)<=j. Thus j mu_std=1+O(j^(-1/2))+O(z/j) uniformly for z=o(1). It follows that (1-mu_std)^(j-1) -> exp(-1). Merely using the first two moments with a 1/j tail would not have been enough for this exact constant; the localized fourth moment pays for the reciprocal.

## Radial factor: 1/j

Let b=e_(o0)-(1/j)sum_i e_(v_i). The unit radial coefficient vector maps under U to sqrt(j)b. Define r_C=b^T(L_C+zI)^(-1)b. By Woodbury on the S_j-fixed block, no standard direction mixes with this radial vector, so

    1-mu_rad = 1/(1+j r_C).

There is a sharp elementary energy sandwich:

    1/(1+z) <= r_C <= 1+4/j.

For the lower bound, apply Cauchy-Schwarz in the energy of L_C+zI using test vector e_(o0): its pairing with b is one, while o0 has degree one in C. For the upper bound, route a unit flow through the single o0-o1 edge, then split 1/j along each of the four-edge paths

    o1 -> right layer1 singleton i -> right layer0 singleton i
       -> left layer0 singleton i -> left layer1 singleton i=v_i.

These paths are edge-disjoint. The flow has divergence b and energy 1+4/j. The inverse shifted energy for zero-sum b is at most the unshifted effective energy (spectral comparison or Thomson's principle). Thus r_C->1 for z=o(1). This yields 1-mu_rad~1/j.

Multiplying the radial and standard factors gives Z_C/Z_B~e^(-1)/j. At the critical fugacity the prior exact ratio is Z_A/Z_B -> 4 e^4 (2theta+3)/(2theta+1). The sorted spectrum implies Z_A>=Z_B; a common full rooted forest has exactly the same weight numerator z^(number of roots) under either board. Hence its overlap mass, summed over all common forests, is Z_C/Z_A, giving the claimed constant.

## Exact finite check

At theta=1, constructed A by the two punctured j-cubes with singleton matching and common origin restored, Cartesian K2; constructed B by the two punctured (j+1)-cubes with singleton matching. With the stated alignment, checked B loses exactly j edges in intersection C. Computed the determinants of 2^(j-1)L_G + j I with integer fraction-free Bareiss elimination, j=1..5 (largest N=126). The ratios below are rounded decimals from the exact integer determinants.

    j     j Z_C/Z_B    j Z_C/Z_A    Z_A/Z_B
    1     .450000000    .083333333    5.40000000
    2     .552737646    .037253921    14.83703277
    3     .509875642    .014709704    34.66253675
    4     .437868898    .006555040    66.79881638
    5     .381253765    .003605512    105.74191181

Replay: label o0,o1 then (s,S,b) with s=0,1 and 1<=S<2^j, b=0,1. In A use nonempty cube edges within s,b, same S vertical padding, singleton seam within b, origin connections within b, and the origin pair. In B map origin ob to (shore=b, support=2^j), and nonempty labels to (shore=s,support=S+b*2^j); use ordinary cube edges within each shore and singleton matching. Intersect the edge lists; form Laplacians and compute the scaled determinants. Finite controls are not the proof of the asymptotic.

## Three archive connections

* [June three-leg apex-prime LRC effective-resistance formula](https://github.com/eliottcassidy2000/math/commit/107589a2be7573ac2f2051a24a0778dcab855ed0): the old cycle resistance leg retains actual short routes instead of scalar spectral mass; here the parallel four-edge routes bound the radial deletion factor.
* [July deck Kirchhoff switching-event rigidity](https://github.com/eliottcassidy2000/math/commit/97aba0f39a817c31d3b5da7aa5347c82e659f5fc): a marked local switching event can defeat aggregate obstruction. Here selecting the exact missing star converts the forest overlap into a one-radial/standard transfer determinant.
* [March merged-metagraph Kirchhoff and tree invariant atlas](https://github.com/eliottcassidy2000/math/commit/89ecde6f4d85dbcb71f2d7d3a2db5a2caced949a): separates spanning-tree counts from full spectral and connectivity invariants. The intersection determinant here is a new absolute overlap, not deduced from either graph's spectrum separately.

This completely identifies the sharp critical-fugacity full-forest overlap on these two sparse boards, not the unrestricted #600 extremum.
