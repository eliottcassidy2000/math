# Projective-plane quorum trees and uniform-subset trees: identical all-cycle Gram, different survival

Session 113/223, [pinned 000009 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000009-hash-based-ppss/README.md). Only the abstract T-of-N selection motif is used. No password, secret-recovery, attack or security protocol analysis.

Extend the [previous all-cycle Gram theorem](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-008-quorum-cycle-overlap-gram-spectrum.md) by replacing local uniform k-subsets with uniform blocks of an arbitrary 2-(b,k,lambda) design. Choices at different active nodes and in different certificates remain independent. Each leaf certificate has exactly k^d leaves.

**Alias theorem.** For every such 2-design, the full centered leaf covariance matrix is identical to the one for uniform k-subsets on b points, at every depth. Consequently *all simple cycle moments of normalized pair overlaps*, including pair variance, are exactly identical. But the common-leaf survival can differ drastically, even between certainty and a probability tending to zero along an infinite family.

Proof: for a uniform design block the probability of containing a given point is k/b and of containing two distinct points is k(k-1)/(b(b-1)), by regular incidence. These are precisely the uniform-subset values. A leaf is selected with probability (k/b)^d; two distinct leaves whose first common divergence occurs after l shared edges are jointly included with probability (k/b)^l * k(k-1)/(b(b-1)) * (k/b)^(2(d-l-1)). No symmetry of the design beyond the named 2-design counts is needed. Thus the covariance matrix of the entire leaf vector agrees entry by entry. For independent centered certificate vectors U_i, the product of pair overlaps along a simple named cycle expands into one constant term plus the full centered cycle contraction tr(Sigma^r); every proper nonempty edge subset has a degree-one vertex and zero expectation. Therefore the whole family of simple cycle moments agrees. This is stronger than aliasing a single fourth moment or a scalar spectrum. We do NOT assert all joint distributions are equal.

## Fano microcosm
Take b=7,k=3. Uniform Fano lines (seven blocks) give pair-child overlap J with P(J=3)=1/7, P(J=1)=6/7. Thus any two full Fano certificates have at least one common leaf at every depth. All 35 uniform triples instead have offspring PGF
 G(z)=(4+18z+12z²+z³)/35.
Both have mean 9/7>1 and the SAME covariance spectrum. The uniform-triple pair common-leaf process has limiting survival 1-q=(15-sqrt185)/2=0.6992647... , since G(z)-z=(z-1)(z²+13z-4)/35. Thus one model always has common physical leaf; the other loses it with positive probability despite identical all-cycle Gram moments. Exact local Fano census: ordered pair counts (0,42,0,7); uniform triples (140,630,420,35). Named point incidences respectively 3/7 and 15/35, pair incidences 1/7 and 5/35, exactly equal.

## Infinite projective-plane separation
For every prime power Q>=2, the projective plane PG(2,Q) has b=Q²+Q+1 points and lines of size k=Q+1. Every pair of lines intersects (identical lines k, distinct lines one), so the common-leaf process survives with certainty. Compare with all k-subsets of the same b points. Local intersection J of two independent uniform k-subsets is hypergeometric; its factorial moments are E(J)_j=(k)_j²/(b)_j, converging to one for each fixed j as Q→infty. Also E binom(J,j)<=mu^j/j!, with mu=k²/b bounded, because the conditional chance of containing a named j-subset of the first block is <=(k/b)^j. Therefore the PGF converges uniformly on [0,1] to exp(z-1) by dominated expansion about 1. Extinction fixed point tends to 1, since that is the only fixed point of this limiting PGF. For each finite Q, mu=1+Q/b>1 and nonzero probability of zero exists, so survival u_Q>0. Taylor expand its fixed-point equation:
 
 mu-1 = (E(J)_2/2) u_Q + O(u_Q²),
 
with uniform cubic remainder from the bounded third factorial moment. Since E(J)_2→1 and u_Q→0, u_Q~2Q/b~2/Q. Thus an infinite family matches every normalized simple-cycle observer at every depth, while the limiting-in-depth true shared-leaf survival is one versus ~2/Q. The order of limits is depth first and then Q. Not just an arithmetic numerical echo: incidence geometry literally changes which named common witness exists.

## Archive roots and peer connection
- [recursive all-cycle spectrum](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-008-quorum-cycle-overlap-gram-spectrum.md): exact covariance and cycle observers that cannot distinguish these two designs.
- [finite entropy incidence Gram](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-cycle-173-entropy-incidence-gram.md): point-pair consistency does not determine joint named relations.
- [Project03 Fano compiler](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-project03-independent-set-compiler-next-two-field-ranks-neighborhood-and-fano-lines.md): binary line structure carries more information than field rank; the projective-vs-uniform example makes that loss quantitative at every depth.
- Peer [K7 Fano-twin #151 census](https://github.com/eliottcassidy2000/math/commit/e52ab5632688b9bae8a600c78627a06e52a000da) also hinges on genuine Fano incidence rather than mere symmetric degree counts. Our example offers a different obstacle to inferring global witness existence from low-order structure.

Pure combinatorial model, not a prime distribution or a general #151 proof.
