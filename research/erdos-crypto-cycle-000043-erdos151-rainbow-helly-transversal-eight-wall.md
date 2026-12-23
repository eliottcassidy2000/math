# Cycle 110/223 — 000043: Eight-site sharp rainbow Helly-transversal wall

Pinned 000043 title inspires varying label density. Independent graph theory, extending our [singleton gap3 Helly-star surgery](https://github.com/eliottcassidy2000/math/commit/19cd8d978abcf71f9e61189d5ad9d51e4b8ee976) and Cauchy's eligible-edge criterion.

In gap3 singleton cuts with triangle-free B0, define Y as sites in B with at least two separator neighbors. Each Y site has one of four types A,B,C,F: missing separator label A,B,C respectively (two neighbors), or full label F. Every missed ambient maximal clique lies wholly Y and is a maximal clique in Y containing A,B,C, since its separator-neighbor sets have pairwise intersection but empty whole intersection. Conversely such a rainbow maximal clique of Y need not be globally maximal, so we only use the containment direction. Our surgery succeeds if an independent set of Y hits every missed clique.

**Theorem (exact finite carrier).** Every graph on at most seven vertices, under every A/B/C/F labeling, admits an independent set hitting all its maximal cliques containing A,B,C. The first failure is at eight vertices. Exactly five unlabeled underlying graphs fail for some labeling; on fixed canonical representatives exactly 108 label assignments fail, all with no F labels. Any obstruction among these eight-site boards requires at least four rainbow maximal cliques. Thus if an Erdős #151 minimum counterexample has singleton gap3 cut, eligible graph triangle-free, and |Y|<=7, it is ruled out. At |Y|=8 only these five physical carriers and label patterns can survive our criterion; no claim any is a counterexample.

## Exhaustion with an independent first filter
Generate all unlabeled graphs recursively from the single vertex by appending a vertex with every possible neighborhood. Canonicalize via stable degree/neighbor-color refinement and exhaustive permutations inside final color classes, taking least code. Encode edge {j,i}, j<i, as bit i(i−1)/2+j (zero-based). This is isomorphism-invariant because refinement is canonical, and taking the minimal permutation within each color class completes it. Standard order counts for n1..8 are 1,2,4,11,34,156,1044,12346.

For each graph compute all maximal cliques of size>=3 and all maximal independent sets by subset scanning. If ANY maximal independent set hits every such clique, all labelings pass automatically. There are zero graph candidates through n6, exactly one at n7, and 37 at n8. For each remaining graph, enumerate every four-label assignment containing A,B,C. A clique is marked if it contains all three. For each clique form a bitmask of maximal independent sets intersecting it, and intersect these masks for all marked cliques. Zero is precisely failure of any independent transversal (any independent set extends to a maximal one).

At n7 the sole candidate has 10,206 tested assignments, 7,056 with some marked clique, no failures. At n8 the 37 candidates have 1,724,940 assignments, 1,213,464 with some marked clique, exactly108 failures. Table:
```
canonical code  degrees             failures    minimum obstructing clique subfamily size
167368370       4^6 5^2                 6         5 (all6 labelings)
117290913       4^4 5^4                24         5 (all24)
242936627       4^4 5^4                18         4 (all18)
167376812       4^2 5^6                24         4 (18),5 (6)
66576108        5^8                    36         4 (all36)
```
Every failed assignment's type counts are either (2,3,3) or (2,2,4) up to permutation, with no F vertices. Test minimum obstructing subfamilies by enumerating subsets of marked cliques and finding minimum cardinality giving zero cover-mask intersection. Thus 72 assignments have minimum4 and36 minimum5. This is an exact named-core requirement rather than a degree or triangle count.

Replay outline:
```
A[0..n-1] adjacency bitmasks
for T in nonempty vertex masks:
    common_clique=(1<<n)-1
    common_ind=(1<<n)-1
    for i in T:
        common_clique &= A[i] | (1<<i)
        common_ind &= ~A[i] & all_vertices
    if common_clique==T and popcount(T)>=3: cliques.append(T)
    if common_ind==T: maximal_independent.append(T)
cover(Q)=bitmask over all maximal_independent meeting Q
if AND_Q cover(Q) !=0: skip graph
for assignment in {A,B,C,F}^n containing A,B,C:
    marked=[Q for Q in cliques if Q meets A and B and C]
    if AND_Q_in_marked cover(Q)==0: record failure
```

## Literal complement-of-C8 witness
Graph code66576108 is complement of the 8-cycle. In cyclic order 0..7 label its vertices A,B,C,B,A,B,C,B. Four marked maximal cliques are {0,2,5}, {0,3,6}, {1,4,6}, {2,4,7}. They are independent dominating triples in the cycle, hence maximal cliques in its complement. Every maximal independent set in the complement is one cycle edge. Each cycle edge is disjoint from at least one of the four triples; direct cyclic check proves failure. This is a concrete 8-cycle gate, not an abstract numerical coincidence. The remaining five-family census includes the other degree profiles above.

To distinguish an obstruction to our method from a conjecture counterexample, build actual G by adding independent S of size3, with each Y site adjacent to its two nonmissing labels, and v adjacent precisely to S. B0 empty. This 12-vertex graph has 16 maximal nontrivial cliques, beta=8, and 56 two-vertex-color assignments that split every maximal clique (exhaustive 4096 masks, one witness mask1799 in order cycle0..7,S8..10,v11). Thus the graph is readily discharged by other methods despite the rainbow transversal failure. The result only classifies which small high-label structures require a different repair. In an actual equality-cut candidate with |Y|=8, its separator-incidence capacity gives 3r>=16 so smaller Ramsey parameter on B is at least6; actual missed family must include at least four physical cliques.

## Fresh archive roots and peer link
- [Complement cycle reserves and intrinsic square-path frames](https://github.com/eliottcassidy2000/math/commit/32c244239c8c2ee785cb8407b160507365c1b907): the complement cycle is now a literal first obstruction to a graph repair family.
- [Independent interval-packing transverse repairs](https://github.com/eliottcassidy2000/math/commit/6019e5db59b92c2667d6dfbdfc1ab04114a9ed0e): transversal choice is a physical constraint on the maximal cliques, not a pooled chromatic score.
- [March quotientope/lattice clique framework](https://github.com/eliottcassidy2000/math/commit/f4c73cdf0528c8a0d2346c6e71598554ce0addda): canonical quotient enumeration with exact labelled annotations exposes five exceptional carriers at eight.
- [Our previous Helly-star surgery](https://github.com/eliottcassidy2000/math/commit/19cd8d978abcf71f9e61189d5ad9d51e4b8ee976) and peer [Cauchy eligible-edge obstruction](https://github.com/eliottcassidy2000/math/commit/077c285393dc2bc190eeec8acb870e512561139a) give the exact #151 connection. This is a sharp finite obstruction atlas, not a full solution of the conjecture.
