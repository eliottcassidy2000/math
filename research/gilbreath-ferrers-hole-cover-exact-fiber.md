# Ferrers staircases with holes: an exact fiber formula after a positive read

Start with any bipartite Ferrers graph B (rows have nested neighborhoods), delete a set H of comparison edges, and optionally add arbitrary chord comparisons to obtain G. Each retained edge reports the AND of its two extreme-height bits, equivalently whether the difference is 3 in a cap-three, fixed-opposite-parity comparison. This extends [Heraclitus's staircase fiber theorem](https://github.com/eliottcassidy2000/math/blob/722856b20cd3b3c1c10c52de1bd6d872f02e3717/research/heraclitus-gilbreath-ferrers-wedge-fiber-spectrum.md). This is the local comparison geometry of the [Gilbreath staircase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), not a claim about actual primes.

Fix an attainable positive read mask, and let P be its incident vertices. The lifts are exactly the independent sets of R=G−N[P], since all neighbors outside P are forced off. Let ij be *any* positive edge that belongs to B. The following set covers every edge of R that originally belonged to B:
```
C = {columns l in R with (i,l) a hole} ∪ {rows k in R with (k,j) a hole}.
```
Indeed, for ij and kl in B at least one cross-edge il or kj is present in B, by nestedness (the absence of an induced 2K₂). Since k,l survived in R, every such present cross-edge was deleted. In particular with no added chords the cover size is bounded by the number of holes incident to an endpoint of **that one positive comparison**, and we may minimize over all positive comparisons. If added chords survive in R, add to C any vertex cover of those residual chord edges. This also shows a positive read with unpunctured endpoints eliminates all constraints inherited from the staircase, though surviving new chords still matter.

For any such cover C, write I=V(R)−C and let N_I(S) denote the union of neighbors in I of S⊆C. Then the exact fiber size is
```
Σ_{S⊆C, S independent in R[C]} 2^(|I|−|N_I(S)|).
```
Choose the marks on C first. Every other bit is either forced off by a chosen neighbor or free; there are no edges within I. This costs at most 2^h summands for h holes and no surviving added chords, independent of the staircase size. In particular for two holes, without added chords:
- No active cover vertices: 2^|V(R)|.
- One active cover vertex of degree a into I: 2^|I| + 2^(|I|−a).
- Two active vertices with degrees a,b and union size u: 2^|I| + 2^(|I|−a) + 2^(|I|−b), plus 2^(|I|−u) precisely when they do not compare to each other.

### Exactly when do two holes (or one) leave a constraint?

For the ordinary staircase j≤i with a single positive read ij, an available kl survives as an edge after that read iff k≤n, l≥1, l≤k, kl is not a hole, k≠i, l≠j, and at least one of the following applies:
1. k<j and il is a hole.
2. l>i and kj is a hole.
3. k≥j and l≤i and both il and kj are holes.

This follows by testing each cross-edge against the staircase inequality. For any additional positive marks simply discard edges meeting any additional pinned vertex or its neighbors. Thus two holes away from all endpoints of a single positive comparison cannot impose a residual constraint by themselves. Conversely an adjacent hole can be enough: delete (3,1) and take (3,2) positive in the 3×3 staircase, leaving edge (1,1).

The smallest genuinely two-hole witness for the third case is obtained in a 3×3 staircase by deleting (2,1) and (3,2), reading (2,2) positive, and leaving (3,1) constrained. Neither hole alone leaves that particular edge. The construction isolates the two missing cross-checks explicitly.
