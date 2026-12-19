# The exact rank process for fixed-residue lattice gluing

[The fixed-frame feasibility test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4680fd7ec6f09098325f59d2d4266d5d71f83bb3/research/heraclitus-shared-source-smith-fixed-residue-frames.md) says whether some lift fills the intended lattice. It also admits a quantitative extension: the **entire sequence of prefix ranks** has explicit transitions, even on failed lifts. This is an ordinary DVR model. The reindexing and renaming identities in [the original Lean source](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L178-L217) do not supply this law or the independence assumption.

Let the residue field have q elements. As in the fixed-frame test, normalize by the target lattice D and reduce modulo the uniformizer. The resulting matrix M has row levels c and column levels a. An entry is zero if c<a, prescribed if c=a, and free if c>a. Assume the containment condition on the original residue frames. Give the free entries independent uniform values. This is also the law under independent uniform higher digits in the original entries subject to containment: each free entry is the next unrestricted digit after the corresponding forced zero digits.

For a row level t, put
- b = number of target rows at level t;
- h = number of input columns at levels strictly below t;
- e = rank of the prescribed c=a=t block;
- r = rank on rows strictly below t.

The rank on rows through t is exactly distributed as

    r + e + rank(U),    U uniform of size (b-e) by (h-r).

This is conditional on the entire preceding panel, not just on r. In particular the ranks alone are a Markov chain. A zero-size dimension gives rank zero.

**Proof.** Restrict to columns with a<=t: other columns are zero on the rows under consideration. With old columns first and old rows first the panel is [A 0; B E]. Here A has rank r, E has rank e, and B is uniform and independent of the preceding rows. Projection of the image to the old rows has rank r. The part of the image with old rows zero is im(E)+B(ker A) in the new row space. The induced map ker A -> k^b/im(E) is uniform: restriction followed by quotient is a surjective linear map on the space of B, since one can extend a basis of ker A and lift a basis of the quotient. This proves the transition.

The rank increment distribution needs no count of possible preceding frames. To generate the rank of a uniform u-by-v matrix, expose v columns; from rank j it stays at j with probability q^(j-u) and rises to j+1 otherwise. The chance of filling D has the simpler product

    product over t of product over i=0,...,b_t-e_t-1 of (1-q^(i-(h_t-R_t))),
    R_t = number of rows strictly below t,

with probability zero if h_t-R_t < b_t-e_t at any level with a nonzero deficit, or if the preceding level was already impossible. This follows because full row rank at the end implies full rank on every row prefix. Alternatively the rank process counts every failure profile by multiplying conditional transition weights. Multiply a probability by q^(number of free entries) to count normalized residue assignments, not distinct integral lattices.

## Small seam and cross-topic reading

Take two inputs with exponents (0,2), target exponents (0,1), and both residue frames the identity. The normalized rows are (1,0,1,0) and (u,0,v,0). At the second level only the old dependency survives, and the lattice fills precisely when u-v is nonzero: probability 1-1/q. There are two free physical slots but only one effective rank direction. This is a literal kernel/quotient version of the [marked atlas's carrier-versus-observer distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md); it is not a law for correlated phases, multiple overlapping observers, or the actual prime tape. Setting u=v preserves both slot marginals and destroys all successful lifts.

The separate [Rule 180 marked-location calculation](https://github.com/eliottcassidy2000/math/blob/ad3e0f518672246b4bb644bd853aede4bb0ccdad/research/heraclitus-rule180-marked-poisson-locations.md) factors over fixed seams once the starts are specified. The shared proof move is to condition on the data that actually protect the factorization: complete preceding panels here, chosen starts there. The present transitions do not assert independence for an overlapping sign panel in Gilbreath.

Enumeration check: over F2, F3 and F5, 697 bounded normalized panels (up to five rows and six columns; four level labels) had 68,137 complete free assignments and 1,464 row-level rank histograms. All agreed with the transition. The proof applies to all sizes, and does not depend on the enumeration.
