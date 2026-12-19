# Coordinatewise precision: a nonnested Smith seam and its exact count

The fixed-frame [prefix-rank law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/456a2547d91d24c68c3fa0b69dbc007a2882fcf1/research/gauss-fixed-residue-smith-lift-exact-layer-rank-law.md) and [mixed column precision](https://github.com/eliottcassidy2000/absolute-shtuka/blob/34c06265c1079173529f13f2130fb40afe519f48/research/hardy-shared-source-smith-mixed-precision-completion-count.md) rely on nested free-coordinate spaces. Prescribing different precision *at each entry* breaks nesting. Here is a realizable counterexample to scalar prefix rank as a sufficient state, and an exact law for arbitrary coordinatewise precision.

## A three-row seam with rank-identical histories

Over a DVR with residue field k of size q, take target exponents (0,1,2), three input lists (0,3,3), and identity residue frames. After normalizing by the target and reducing, the only relevant columns are the three exponent-zero columns; all exponent-three columns are zero. Prescribe digits entrywise so the relevant panel is

    [1  1  1]
    [u  1  0]
    [1  v  0]

with u,v independently uniform. For the two free entries, prescribe zero modulo the uniformizer to precision 1 at u and precision 2 at v, exactly the containment floor for each. Prescribe one more digit at all other relevant entries, with the displayed normalized values; all three original residue frames are still identity. Subtracting the third column from the first two leaves the bottom 2 by 2 panel [u,1;1,v]. The rank after the second row is always 2, but the conditional success probability is 1 if u=0 and 1-1/q otherwise. Overall it is 1-1/q+1/q^2. The previous random entry becomes visible after quotienting by the *new* free direction. The issue is not a larger residue field or a noninvertible initial frame.

## Exact general law

Work in the normalized row space V=k^n. For each column j the independent uniform choice is an affine space b_j+F_j, with F_j the span of its free coordinate axes. The formula even permits arbitrary linear F_j. For a subspace U of V*, write

    d_j(U) = dim U - dim(U ∩ F_j^perp).

All columns lie in the annihilator of U with probability zero if some b_j does not annihilate U ∩ F_j^perp. Otherwise the probability is q^(-sum_j d_j(U)). Indeed the restriction F_j -> U* has rank d_j(U), and the compatibility test is exactly membership of the target restriction in its image. The choices in separate columns are independent, unlike the projections of an evolving row history.

To recover the probability of full rank, sum these probabilities over U with coefficient (-1)^dim(U) q^(dim(U)(dim(U)-1)/2). For a fixed realized matrix the subspaces counted are precisely the subspaces of its left kernel. The weighted sum is 1 for zero kernel and 0 otherwise, by the finite q-binomial identity at 1. This also gives the whole corank law: for each d, the unweighted sum over dim(U)=d is E[[K choose d]_q], where K is the corank; this triangular system has diagonal 1. Apply it to any chosen set of rows by restricting b_j,F_j to that row set. No independence of the resulting rank reports is claimed.

For an entry in row exponent c and column exponent a with marked precision s, containment first forces the prescribed lower min(s,max(c-a,0)) digits to zero if c>a. The normalized residue is free exactly if c-a>=s and otherwise fixed (when c<a it is zero). Thus this counts even when free sets go in and out rather than only expanding. It is a finite linear model, not a reconstruction of an absolute shtuka; [renaming and reindexing in the original Lean source](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L178-L217) do not impose this distribution.

This gives an exact version of the [marked atlas's common-witness distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md): local ranks can agree while the annihilator directions that govern a further read differ. As in the independent fixed-seam [Rule 180 location law](https://github.com/eliottcassidy2000/math/blob/ad3e0f518672246b4bb644bd853aede4bb0ccdad/research/heraclitus-rule180-marked-poisson-locations.md), choose a conditioning object that actually separates the factors. There is no inference about dependencies in the real prime-gap tape.
