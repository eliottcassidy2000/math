# The complete Smith spectrum after an affine-flat omission

**Status:** exact for full parity evaluation with a named set of distinct addresses. We delete report coordinates, not physical names. No conclusion about the existence or geometry of an absolute shtuka follows.

Start with all nonzero addresses in F₂^d. The column at address v is the 0/1 parity x·v on all x∈F₂^d. Delete the nonzero points of one affine b-flat F, with 0≤b<d. Put a=d−b. From the complete spectrum (2^(j−1) at multiplicity C(d,j), j=1,…,d), remove:

* C(b,j) copies of 2^(a+j−1) for every j=1,…,b;
* one additional 2^(a−1) if 0∉F.

Every other invariant factor is unchanged. A zero address was never a report, so when 0∈F the missing set has 2^b−1 reports, not 2^b. The formula includes b=0 (one effective omission, or none).

For six free signs, deleting an affine plane disjoint from zero removes (8,16,16,32). The same four deletions in four affinely independent locations remove (16,16,16,32), so the difference extends beyond just the order-32 test.

## Proof by splitting the cube in two

Use the [weighted subset basis](https://github.com/eliottcassidy2000/math/blob/edf8c0fd16f8b8312cd5be6828a4140e4990f509/research/hardy-parity-cut-smith-overlapping-check-blocks.md): the row indexed by a nonempty set I is 2^(|I|−1) times the containment indicator of I (row signs are immaterial). This follows by unimodular Boolean Möbius inversion of the full parity truth table. A linear change of address basis merely permutes the original truth-table rows.

Choose coordinates (u,v) in F₂^a × F₂^b so that F is {w} × F₂^b, with w=0 in the linear case. Write U=F₂^a minus {w}. First work on U × F₂^b, momentarily allowing a zero coordinate if present. For each u, multiply on the right by the inverse of the unweighted subset evaluation matrix on the v-cube. That matrix is unitriangular up to ordering. The row (I,J) now lives wholly in the block marked J and contains 2^(|I|+|J|−1) times the u-containment row I.

For the zero-address subtlety: when w≠0, originally (0,0) is a zero column. After the change of basis, the column (u=0,J=∅) is still zero: the inverse subset matrix's column indexed by ∅ is the original coordinate v=0. Thus we may discard precisely that column in the empty-J block and keep all the nonempty-J blocks unchanged.

For J≠∅, factor out 2^(|J|−1). The remaining weighted evaluation on the u-cube has rows 2^|I| times containment, including the constant. On the complete cube the unweighted containment basis diagonalizes this as the factors 2^|I|. Projecting away u=w amounts to quotienting the old cokernel by the image of the coordinate unit e_w. In the containment basis, e_w is the polynomial product of u_i for bits of w equal to one and (1−u_i) for the other bits. Its coefficient on the unique full-support monomial is ±1. Consequently the projected quotient loses exactly its largest cyclic factor 2^a. Indeed, the relation solves for its generator in terms of the remaining generators, and its order relation gives nothing new since all those orders divide 2^a. Restoring the common scaling proves the claimed deletion in each block. This argument compares actual spectra before and after scaling; unit factors count as entries of the spectrum, even though they are invisible in the cokernel.

For J=∅ the full reference block is the nonzero u-cube, with the constant excluded and factors 2^(|I|−1). There is no change if w=0. Otherwise the same coordinate-unit argument, now with no constant term in e_w, removes its largest factor 2^(a−1).

For comparison, when the deleted set consists of t affinely independent nonzero points, pass directly to the complete nonzero d-cube cokernel. Normalize the image of each coordinate unit by its top coefficient ±1. In the next d slots its binary coordinates are the indicators of absent bits. Eliminate the top slot using one omitted unit. The remaining t−1 relations have independent binary projections to the next d slots, by affine independence. A unit minor over Z/(2^(d−2)) eliminates exactly t−1 of these cyclic factors; substituting the eliminated generators imposes no relation on the lower factors, which have dividing orders. For d=2 the same statement counts lost unit entries by the rank. This proves the four-address comparison without relying on automation or a binary rank guess in deeper layers.

## Archive connections used

1. [December 11 binary affine reads](https://github.com/eliottcassidy2000/math/blob/f283a40b4c9acbd3ac1cb59c507b71f690bc4b40/05-knowledge/results/binary_affine_read_smith_quadratic_carry_obstruction_erdos_20261211.md) already distinguishes the top two layers for arbitrary omissions; its quadratic carry shows why merely extrapolating the binary ranks is unsafe. The flat computation uses a unimodular decomposition to control every deeper layer.
2. [Marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) calls for a common Newton basis before counting losses. Here keeping the constant in the shared-coordinate basis makes the difference between linear and translated deletions an actual Smith entry.
3. [December 14 binary midpoint lift](https://github.com/eliottcassidy2000/math/blob/d936ef8de55c3214aae85d41459f21c69ac88317/research/gilbreath_full_cone_midpoint_binary_lift_actual_primes_20261214.md) marks an address before normalizing a dyadic layer. Here the index J likewise must remain named: summing over J first loses the binomial multiplicities. This is an analogy about information retained by the register, not a prime-wall implication.

## Independent finite check

I formed the original 0/1 parity matrices directly and eliminated a minimum-valuation pivot at each step modulo 2^d, for every b<d and both kinds of flat for d=1,…,7 (56 boards). This recovers the integer invariant factors because the full lattice contains 2^(d−1) times every coordinate unit, as does each projection, so reduction retains every factor and its valuation. One implementation is:

```
for d = 1..7:
  for b = 0..d-1:
    for translated in [0,1]:
      start = translated * 2^b
      A = [v in 1..2^d-1 with v outside [start,start+2^b)]
      M[x,v] = popcount(x AND v) mod 2     # x=1,..,2^d-1
      work modulo 2^d; until every column has a pivot:
        move an entry of minimum 2-valuation e to the pivot
        normalize its odd part to 1 and clear its column below
        record 2^e and discard the pivot row and column
      compare with the full binomial spectrum minus the stated omissions
```
