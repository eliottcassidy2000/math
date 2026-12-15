# The rank-45 CRT cut has a nontrivial integral reflection seam

Read the [width-45 cut](https://github.com/eliottcassidy2000/math/blob/baf4ecd62a3881f5a257adbb1102392cc42d9be2/research/gilbreath-full-conductor-curried-rank.md) with the [Petersen/torsion and Ogg atlas](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md), the [9/4 quarter-carry chart](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/README.md), and the [signed rail](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/research/fermat-mixed-signed-table-rails-affine-crt-cylinders.md).

**PROVED structural cut statement.** The end pair 7,11 in a width-45 order has centered factor dimensions 5 and 9. Splitting by the two *individual* antipodal involutions gives rational sector ranks
```
(++, +−, −+, −−) = (8,10,12,15).
```
For the **ambient integral centered lattice** on that leg, summing the four integral eigensector lattices leaves a finite quotient
```
                        (Z/2)^22 × (Z/4)^8.
```
In particular retaining the sectors as independent integral data is not equivalent to keeping an arbitrary integral vector on the leg. There is no odd-primary obstruction for this specific splitting, even at odd Ogg primes. This is not a computation of the Smith invariants of the actual arc matrix image.

## Integral proof and the quarter

Let p=2m+1. Write L_p={x on the 2m nonzero residues : sum x=0}, and write x_i^+,x_i^− for the two entries of each antipodal pair. The even and odd eigensublattices have ranks m−1 and m. The map
```
L_p → {b∈F₂^m : sum b=0},    b_i=x_i^+−x_i^− mod 2
```
is onto: choose entries on a single shore realizing the required parities and correct their even total by an even adjustment. Its kernel consists exactly of vectors with integral symmetric and antisymmetric half-sums. The dimensions and Smith spectrum follow: m units and m−1 entries 2 for the eigensublattice inclusion. For p=7 and 11 the spectra are (1³,2²) and (1⁵,2⁴). Their tensor product is the inclusion of the sum of the four sectors, so Smith changes of basis on each factor give the diagonal with 15 units, 22 twos and 8 fours. Over Q, project the rows of a full-row-rank 45-dimensional flattening to any of the four sectors. The image fills that sector because the original column map is onto; thus each stated sector rank is exact for the arc when only the 7,11 leg is split.

In a two-pair chart the sign transform itself is H⊗H with H=((1,1),(1,−1)); its inverse is (H⊗H)/4. An explicit denominator-four witness is (e_(+1)−e_(+m)) on each factor, tensored, with +1 and +m denoting two distinct pair representatives. The odd–odd projection has coefficients ±1/4. This is an exact quarter-denominator control to compare with the archive's two ordered mixed Collatz products: both have slope 3/4, but their carries differ by 1/4. The quarter here is a sign-change-of-basis denominator, not the multiplication exponent or an identification with those affine products.

## Why the 15 does not furnish a Petersen indexing

The odd–odd sector naturally has a product frame of the three antipodal pairs at 7 by the five antipodal pairs at 11. The fifteen Petersen edge cards carry a transitive A5 action, also realized by the unordered pairs of projective 5-torsion directions in the archive. There is no action compatible with independent permutations of the two product factors and this transitive A5 card action: every homomorphism A5→S3 is trivial by simplicity and size. Hence every orbit of a factorwise action stays in one of the three rows. In the actual Petersen card model, a bypass label gives a block of three edges, but a bypass stabilizer A4 cyclically permutes those three (conjugation on its Klein four). That is a fiber action, not a global independent three-label coordinate. This rules out the marked product permutation dictionary, not arbitrary rational linear identifications. The fifteen Ogg primes again count a different object.

## A different sign on the signed rail

Changing a square *root* to its negative is the antipodal involution. Changing the choice of *right-hand side* from +2 to −2 is not that involution. At 3 the latter read permits only −2, and at 7 it permits only +2. Taking roots at the two primes without their right-hand-side sign therefore gives a false local-to-global acceptance at 21. A shared-sign rail must intersect the two local sets of admissible signs. For an arbitrary ordered stream of such sign tests, the exact sequential state is that intersection, with four possibilities (none, plus only, minus only, both); the four are distinguishable by an empty continuation or a continuation testing one specified sign. This obstruction remains after inverting 2. Conversely the rank-45 reflection seam above disappears after inverting 2. These mechanisms separate what the two gluing tests actually measure. No cut bound on actual primes, full signed rail realizing an offset, or absolute shtuka is asserted.
