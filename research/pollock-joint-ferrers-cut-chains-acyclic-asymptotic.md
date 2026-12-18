# The acyclic fraction of compatible three-part Ferrers cuts

**PROVED for the majority CRT model.** Fix any labelled Ferrers orientation on two nonempty parts A,B of sizes m,n. Attach k labelled vertices in a third independent part C. Among attachments with no directed four-cycle, the acyclic proportion tends to **1 / binomial(m+n,m)** as k tends to infinity, for every fixed initial Ferrers orientation. The error is O(((m+n)/(m+n+1))^k), with constant depending on the two old parts. This is an orientation count, before choosing axis signs. It is not a density statement on actual prime or polynomial values.

## Two cuts per vertex, one chain across vertices

Write the old orientation in canonical alternating source layers. Let P_A (similarly P_B) be the inclusion poset of cuts consisting of every vertex in earlier A-layers and any subset of the current A-layer. The empty and complete cuts are included; count each subset once. The [one-vertex case](https://github.com/eliottcassidy2000/math/blob/5da6241908ca5795fb7f358527710a06503867ad/research/hardy-pollock-singleton-third-factor-two-independent-ferrers-cuts.md) identifies these two independent cuts for any new vertex c: its old in-neighbors U_c are their union. This is the condition against a four-cycle involving just one new vertex. A four-cycle involving two new vertices c,d exists exactly when U_c and U_d are incomparable: choose x in U_c minus U_d and y in U_d minus U_c to get c→y→d→x→c. There are no four-cycles using more new vertices. Thus all assignments are exactly the maps C→P_A × P_B with chain image. This gives a one-sided counting refinement of the [full-neighborhood nesting classification](https://github.com/eliottcassidy2000/math/blob/8cc6ff3d1ff4cd72d92eb882dbb338057784bc6a/research/cauchy-pollock-cross-ferrers-majority-bank-exact-census.md), without quotient weights for tied rows.

Acyclic assignments are exactly the maps whose image is a chain in P_all, the cuts of the entire alternating layer sequence. Necessity follows by the one-vertex common-cut test and the same nesting requirement. Sufficiency follows by inserting every new vertex at its assigned cut in an old topological order: nested cuts can be realized simultaneously, by ordering each layer according to the first such cut containing each old vertex. Vertices of C at the same cut have no edges between them.

## Exact chain formula and limit

If q_t(P) counts strict t-element chains of P, then the number of maps from k labelled vertices with chain image is
```text
N(P,k) = Σ_t q_t(P) · t! · S(k,t),
```
where S is a Stirling number of the second kind. Choose the actual image, then choose a surjection. Both posets have longest chains of length M=m+n+1. An old layer of size s contributes s! to the number of maximal-length full cut chains, by inserting its vertices one at a time. Thus q_M(P_all)=product of all layer factorials. A longest chain of P_A × P_B is two such side chains shuffled in binomial(m+n,m) ways. Hence its q_M is larger by exactly that factor. For fixed t, t!S(k,t)=t^k+O((t−1)^k) by inclusion–exclusion. The stated ratio follows. Summing over all labelled old orientations of the same sizes does not change the leading ratio.

A short computation of q_t uses a chain polynomial. For the cut poset of any sequence of ℓ nonempty layers, this polynomial (including the empty chain) is
```text
(1+z)^(ℓ+1) Π_L [Σ_{j=0}^{|L|−1} (j+1)! S(|L|,j+1) z^j].
```
The ℓ+1 boundary cuts are optional singleton factors. A chain of j interior cuts in a layer of size s corresponds to an ordered partition into j+1 nonempty blocks. For the product poset, first obtain the number of weak chains of length t on each side by Σ_i q_i binomial(t−1,i−1); multiply those two numbers and invert the same triangular transform to recover its q_i.

## Five slots: the exact two checks in these cut coordinates

As the [four-versus-five-cycle result](https://github.com/eliottcassidy2000/abstract-structures/blob/a7b1d8e5ba57e4138335d7d74d466c8ef3c25515/abstract-concepts/pollock-tripartite-four-five-cycle-majority-structure.md) shows, the four-slot test does not decide the next arity. For a valid chain of cuts the five-cycle test uses only:

- One new vertex c: a directed old path of length three from an old vertex outside U_c to an old vertex inside U_c. In the layer order this is just a path through four consecutive-in-the-path alternating layers of strictly increasing layer index (intervening layers may be skipped).
- Two new vertices c,d with U_c strictly contained in U_d: some old edge y→z with y outside U_d and z in U_c. Any x in U_d minus U_c completes c→x→d→y→z→c; the three indicated sets are disjoint.

Every directed 5-cycle has exactly one or two vertices of C, since the old graph is bipartite and C is independent. Its position relative to those vertices gives the listed path or edge, so these checks are also sufficient. For example, give every C vertex the same U_c. This kills the two-new-vertex failure but does not kill the one-new-vertex failure; repetitions of a cut cannot repair that old path.

## Finite replay

Enumerate all orientations, first testing directed squares and then acyclicity. Independently enumerate all alternating old-layer partitions, form each cut pool by taking all subsets at one layer after including its predecessors, and count ordered k-tuples of pairwise comparable cuts. The results (m,n,k : no four-cycle / acyclic) agree:
```text
1,1,2 :   28 /   18
1,1,4 :  292 /  162
1,2,2 :  152 /   78
1,2,3 :  736 /  330
2,2,2 : 1180 /  426
2,3,2 : 7868 / 2286
```
These compare 72,480 orientations in total. At (2,2,2), the two cut checks for five cycles also agree with directed-cycle DFS on all 1,180 four-cycle-free orientations, recovering the prior count 168. The [mixed-chart conflict test](https://github.com/eliottcassidy2000/math/blob/7a399c98211c17fe12d424e632e92560f9ac3bd6/research/pollock-three-prime-ferrers-tetrahedron-conflict-forest.md) remains necessary for applying the signed-cube idea beyond the majority chart; in particular a comparison graph alone cannot see [dictator toggles](https://github.com/eliottcassidy2000/abstract-structures/blob/b13cbf7798d140757e1deb0896ca6a998ce131b2/abstract-concepts/pollock-dictator-toggle-cross-chart-order-ideal.md).
