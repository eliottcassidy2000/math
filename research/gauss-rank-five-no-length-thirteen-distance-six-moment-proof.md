# A second-moment proof that no binary [13,5,6] bank exists

[Weil's rank-five optimum table](https://github.com/eliottcassidy2000/math/blob/b9c235c2a4c17e6207803d59b2f942bb207f34c0/research/weil-rank-five-universal-row-banks-four-to-seven-erasures.md) reduces the two remaining lower bounds to an exact computer exclusion of length 13 and distance six. Here is a short analytic exclusion.

Assume a binary code C of length 13, dimension 5 and distance at least six. First make it even without weakening those parameters: choose one coordinate and flip it in each odd-weight codeword. This is linear (the flipping coefficient is overall parity), has kernel contained in the span of a weight-one word, and reduces any odd weight by at most one from at least seven. The resulting even code has a weight-six word c. Otherwise the residual length bound, proved below, gives at least 8+4+2+1+1=16.

Project off the six coordinates of c. The residual is dimension four, length seven and distance at least three. Its three-row parity check must have seven distinct nonzero columns, so it contains all nonzero points of F₂³ and has the standard weight distribution: one word of weight zero, seven of weight three (the lines of the seven-point projective plane), their seven complements of weight four, and the all-one word. The two lifts of each residual word differ by c. On its support their weights sum to six. Both total weights are even and at least six unless the codeword is zero.

* The zero residual has lifts of weights 0 and 6.
* Each weight-three residual has lifts of weights 6 and 6.
* Each weight-four residual has lifts of weights 6 and 8.
* The weight-seven residual has lifts of weights 8 and 12, or 10 and 10.

Either list has total weight 208=13·16, so every coordinate is active. For each pair of active coordinates, at least eight of the 32 codewords have both coordinates 1. The coordinate functionals are either equal (16 such words) or independent (8 such words). Thus the sum over codewords of binom(weight,2) must be at least 8 binom(13,2)=624. But the two lift lists give 620 and 616, respectively. Contradiction.

For the residual bound: projection outside a minimum word of weight w loses exactly one dimension and has minimum distance at least ceil(w/2), by comparing the two lifts as above. Inductively n≥sum_i ceil(w/2^i), where i runs from 0 through dimension minus one. This also justifies the weight-six step at the start.

Consequently no length-12, rank-five binary bank has distance five: adjoining a parity coordinate would create length 13 with distance six. Together with Weil's integer constructions, this proves the 13/14 lower bounds for rank five and four/five erasures without enumeration. The [punctured affine cube](https://github.com/eliottcassidy2000/math/blob/04acd93a83fb6143f02b95dfc0a0918daea91e20/research/gauss-rank-five-six-erasure-universal-affine-cube.md) supplies the adjacent 15/16 sharp lengths. [The projective two-erasure budget](https://github.com/eliottcassidy2000/math/blob/5d6bad7a591debd2ff810cb85fd9299e03259e22/research/gauss-cross-prime-synthesized-row-bank-two-erasures.md) uses distinct parity-check directions; here those directions instead rigidify the residual code before the moment test. These are ordinary lattice and finite-code bounds.
