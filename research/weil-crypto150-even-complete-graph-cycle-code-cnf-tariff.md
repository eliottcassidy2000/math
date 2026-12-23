# Exact CNF clause count for even-subgraph predicates on even complete graphs (directory 150)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000150-depth-three-lower-bound/README.md) motivates parity blocks and CNF resource bounds. Here the predicate is ordinary membership of a graphic binary cycle space, with no auxiliary variables or extra OR-of-CNFs layer.

For K_n on named vertices let x_e be edge bits and C the set of even subgraphs (every vertex degree even). A clause forbids one assignment on its chosen support. We count clauses, with arbitrary width allowed.

**Theorem.** For even n≥6 the minimum number of clauses in a CNF defining C is exactly
                            (n−1)2^(n−2).
At n=4 the exact minimum is 10 (finite set cover), and at n=3 it is 3. For n≥4 of either parity, if only vertex-star-supported clauses are allowed, the exact minimum is (n−1)2^(n−2). The odd n≥5 unrestricted minimum is left open here.

The familiar upper bound for general n uses all odd assignments on n−1 vertex stars; the last degree condition follows by the total-degree identity.

## Why every clause may be put on a cut

Any clause valid on C forbids a partial assignment not in the projection of C. By linear separation there is a dual codeword supported in that partial assignment on which its parity is odd. The dual of C is the cut space. In K_n every nonzero dual word is the crossing edge set δS of a nontrivial bipartition, and neither shore is disconnected. Replace the original clause by the clause on that cut forbidding just the projected assignment. This stronger clause is still valid on C. All clauses can be replaced simultaneously without changing the accepted set: the new satisfying set lies inside the old C and contains C. Remove duplicate clauses. Hence we may assume each clause forbids one specific odd assignment on a cut. Call a clause a star if one shore is a singleton.

Let P=2^(n−2), the number of odd patterns on each star. Let M_v be the set of missing odd star clauses at v, M=Σ_v |M_v|. Thus there are nP−M star clauses. Let z be the number of nonstar clauses.

## Pairwise compatibility, and star-only exactness

Two missing patterns at distinct vertices u,v are compatible when they assign the same value to the shared edge uv. For every such pair there is an edge vector with syndrome exactly {u,v} realizing these two patterns: after assigning the two stars, the remaining K_(n−2) is connected and the remaining degree requirements have even total. Thus a star-only bank cannot have any compatible pair of missing patterns.

If r vertices have nonempty missing sets, then at each of these vertices, the r−1 edges to the others must be fixed across all missing patterns, opposite to the corresponding values at those other vertices. Otherwise a compatible pair exists. For r<n, this bounds total missing patterns by r 2^(n−r−1)≤2^(n−2)=P, since r≤2^(r−1). For r=n, each missing set contains at most one pattern, giving total n≤P when n≥4. Consequently every star-only bank costs ≥(n−1)P, attained by dropping one entire star. It can also be attained by omitting the half-patterns at two vertices assigning opposing shared-edge values. This explicitly explains the pairwise incompatibility alternative to a whole-star omission.

## Supersaturation when n is even

Let B be the number of compatible missing-pattern pairs across unordered vertex pairs. Assume n even; then a syndrome with every vertex odd is feasible. Sample an edge mask uniformly in that affine syndrome class. Each odd vertex-star pattern has probability 1/P; each compatible pair of odd star patterns has probability 2^(−(2n−5)), by the same remaining-connected-graph extension with all remaining degree requirements odd (even total). Let K be the number of sampled stars falling in their missing sets. Then
                  E K=M/P,
                  E binom(K,2)=B/2^(2n−5).
Since binom(K,2)≥K−1 for every integer K≥0,
                         B≥2^(n−3)(M−P).                (1)
The all-odd syndrome is exactly where even n is used. This inequality does not extrapolate to odd n.

Now for each unordered pair u,v sample instead the syndrome {u,v}. Among these masks, failure to be caught by any star clause means both active odd star patterns are in their missing sets. Summing this probability over all pairs gives B·2^(−(2n−5)). These uncovered masks must be removed by nonstar clauses.

A cut of size d crosses exactly d pairs u,v. In a syndrome {u,v}, an odd cut assignment can occur only when u,v are on opposite shores; then its probability is exactly 2^(−(d−1)), since any cut pattern with the prescribed odd total parity extends to the two connected shores, all with equal fiber sizes. Thus a specific nonstar clause removes, across the whole collection of pair-syndrome distributions, probability mass d 2^(1−d). In K_n a nonstar cut has d≥2(n−2)=2n−4. The function d 2^(1−d) is decreasing at d≥2. A union bound therefore yields
 B·2^(−(2n−5)) ≤ z (2n−4) 2^(−(2n−5)),
 or B≤(2n−4)z.
Combine with (1). At n even≥6, 2^(n−3)≥2n−4. If M≤P the star toll alone suffices. Otherwise z≥M−P, and total clauses nP−M+z≥(n−1)P. This proves the exact unrestricted CNF lower bound.

At even n=6 the two constants are equal; at n≥8 strict when M>P. In particular for n even≥8 every optimal cut-normalized CNF can be taken to have only star clauses: if M>P the required z is strictly greater than M−P, if M<P too many stars are used, and if M=P any nonstar is extra. The classification only concerns cut-normalized representatives.

## Small-order check

At n=3 equality of all three edge bits can be enforced by a cycle of three implications; fewer than three clauses cannot exclude all six noncode assignments since a valid clause excludes at most two.

For n=4 there are 56 noncode edge masks and 40 valid cut clauses: 16 star clauses and 24 two/two-cut clauses. Exact minimum is ten, thus smaller than the twelve-clause star-only minimum. Number edges in order 01,02,03,12,13,23 as bits 0,...,5. Each pair (d,v) below denotes a clause forbidding x&d=v:
```
(7,1),(7,2),(25,1),(52,4),(42,8),
(25,16),(51,19),(51,32),(42,42),(52,52).
```
These ten clauses cover all 56 noncode words while accepting all eight codewords. For lower bound, enumerate cuts with vertex3 excluded, generate each odd assignment, and record its covered noncode masks. Exact search recursively chooses one uncovered mask, branches over all valid clauses covering it, prunes at incumbent number, reuses a memo of smallest prior number for identical uncovered set, and prunes when current depth+ceil(uncovered_count/max_single_clause_newly_covered)≥incumbent. Starting at incumbent twelve, 5,325 recursive calls and 4,249 memoized states certify optimum ten. The general even theorem is analytic; this finite check is used solely at n=4.

## Archive joins

- [Four-tournament parity return star versus triangle](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/four-tournament-parity-return-star-versus-triangle.md): the same scalar parity has different named carrier shapes. K4 here is the exceptional small threshold where two/two cut clauses actually improve a purely star bank.
- [Moore57 six-star physical parity alias](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/moore57-six-star-physical-parity-alias-first-at-twelve.md): shared named anchors allow pairwise aliasing of star information. Our missing-pattern compatibility graph gives a finite exact charging argument for how nonstar checks can repair aliases in a complete-graph parity code, not a result on existence of Moore57.
- [Owner-cut resurrection calculus](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/05-knowledge/results/lrc14_owner_cut_resurrection_calculus_codex_s237.out): clauses correspond to named ownership cuts rather than anonymous constraints. The cut normalization here makes every clause a specific named violated graph cut and its pair-syndrome coverage exactly computable.
- Peer [Kaczynski functional-graph switch gluing](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/kaczynski-crypto-note-142-functional-graph-switch-gluing-homology-spheres.md): retained constraints name actual edges and gluing relations. Our parity code is the abelian cycle-space side, with rigorous clause cost; it does not recover nonabelian relations or recognition undecidability.

No OR-of-CNFs bound, general CSP complexity classification or PH noncollapse is established.
