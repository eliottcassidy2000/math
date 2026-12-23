# 218 — Exact matching-root gluing at the two extremal essential-cover sizes

Dec 23, 2026. Cycle 10/223. [Source 218](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size) proves an essential Boolean cube hyperplane cover needs ceil(n/2)+1 hyperplanes, using the counting criterion of 214 and growing a crowded system after freezing its variables. Reread intro, grow and two, the source's full substantive mechanism. Here we derive a sharp intrinsic incidence structure of near-extremal covers: the choices of marked roots for a common Hall frame have an exact clique-complement dictionary. This does not classify actual affine coefficients.

## Setup

Let m affine hyperplanes form an essential cover of a real product of lists, every list having at least two values, every variable used. No hyperplane is redundant. Assign variable i capacity c_i=|L_i|−1, total C=∑ c_i. Let E be the set of hyperplanes and W(J)=∑_{i appearing in any equation of J} c_i for J⊆E.

Assume C=2m−s with s=2 or 3. In the Boolean case these are exactly the two near-saturated cases at the minimal m of source 218. A proper nonempty set J of equations is called tight if W(J)=2|J|−1.

## Theorem

1. Every nonempty proper J satisfies W(J)≥2|J|−1.
2. For distinct inclusion-minimal nonempty proper tight sets J₁,...,J_h, their complements D_i=E\J_i are pairwise disjoint, nonempty sets.
3. Choose any s distinct marked rows (assuming m≥s). Give those rows one capacity token and each other row two. Variables are duplicated c_i times. A perfect matching of row tokens to incident variable tokens exists **iff the s marked rows are not all contained in any one D_i**. In particular the exact number of distinct admissible root sets is

       C(m,s)−∑_i C(|D_i|,s).

The same iff holds for repeated root marks (at most two marks per row), interpreting a root as subtracting one token. Thus at s=2 the forbidden pairs of distinct roots are exactly a disjoint union of cliques; at s=3 the forbidden triples are complete 3-uniform blocks on those same complements. A row outside all complement blocks is a universal admissible root.

### Proof of 1: a second deficit is impossible

The source grows a crowded set using the following operation, here with arbitrary spare capacities. If J is nonempty and W(J)≤2|J|−2, and J is proper, it cannot cover the box by essentiality. Freeze variables of J at a vertex missed by it. The remaining equations cover the resulting face. By the contrapositive of source 214's counting criterion, some nonempty subset K of remaining equations, restricted to unfrozen variables, has spare count≤2|K|−2. Therefore W(J∪K)≤2|J∪K|−4. If still proper, repeat, keeping existing deficit and adding another two. Eventually all equations are used, giving C≤2m−4, contrary to s=2 or 3. This proves 1, including unequal capacities.

### Proof of 2: tight complement blocks

W is submodular because it is a weighted union size. Suppose two distinct minimal tight sets J,K have a proper union. If disjoint, W(J∪K)≤2|J∪K|−2, contradicting 1. If they intersect, submodularity gives

    W(J∪K)+W(J∩K)≤2|J∪K|+2|J∩K|−2.

Both terms attain their lower bounds from 1; hence J∩K is tight, violating minimality. Thus J∪K=E. Their complements are disjoint, as asserted. Every tight set contains some minimal tight set.

### Proof of 3: exact Hall threshold

For a root multiset R, the number of tokens on rows J is 2|J|−|R∩J| (multiplicity). The total demand equals C. Hall's condition for the cloned incidence graph is precisely demand(J)≤W(J) for all row sets J; partial clone sets can only have lower demand. For proper sets with W(J)≥2|J| this holds automatically. For tight sets it holds iff the root multiset hits J. Thus it is enough to hit every minimal tight J_i, which is exactly the stated complement-block exclusion. Because the D_i are disjoint, no distinct nonempty root set is forbidden twice, giving the count formula.

Admissible root marks always exist: if no D_i covers all rows (as each J_i nonempty), pick two rows in different blocks or one outside every block, and fill any other needed marks with distinct rows when m≥s. Small m cases can use repeated marks.

## Structural consequences

At a saturated cover the usual Hall obstruction is not a missing rank of the entire matrix: after choosing two marked exceptional rows every other equation can claim two distinct spare values, with the exact choices of roots priced by disjoint complement blocks. This is stronger than merely |variables|≤2m−2. It explains why a chain of genuinely independent crowded subcovers cannot be saturated: each costs a full two-value deficit.

Every variable token not assigned to a marked row is not necessarily absent from it; matching certifies an incidence assignment, not separability or a nonzero permanent. Nor are the affine hyperplanes uniquely reconstructed from this data. The theorem gives an exact finite support condition which can be used before solving the coefficient and residue portions of the source.

## Archive joins

- [March interval spectrum elementary symmetric polynomial](https://github.com/eliottcassidy2000/math/commit/0e43c5505cdf69814fc2efe8d7e4becbf1560d7a): its binomial coefficients appear after naming a spectral interval; here binomial counts C(m,s) subtract exactly the disjoint forbidden root blocks, a separate combinatorial identity.
- [March Grinberg–Stanley determinant/permanent transfer](https://github.com/eliottcassidy2000/math/commit/a10c38083fa0c72d56165cf1a7b9abb613807058): the Hall frame is what precedes the complementary determinant/permanent selection. The new support lemma avoids treating a nonzero generalized diagonal as a nonzero permanent.
- [March Striker/Chapman poset audit](https://github.com/eliottcassidy2000/math/commit/032a7fc68559ae62b71b7c8d38d6a4f210935a0f): its action ambiguity emphasized that the named poset must be specified before claiming equivariance. Our root frame is defined intrinsically from minimal tight neighborhoods rather than a visual choice of triangle axis.

This is a weighted incidence theorem for near-saturated essential covers, not a classification of all equality affine equations or an absolute arithmetic construction.
