# Every named pair has positive split weight: insertion debt and weighted cycle ambiguity

The two-port split J(u,v) counts ordered complementary nonempty directed Hamilton paths, the first starting at u and the second ending at v. This extends the two-port decoder [previous note](https://github.com/eliottcassidy2000/math/commit/e0f92eeb90b6b1f1e7cc9c41e6b5c81a7616749b) and the seminar correction about positivity ([peer's flow argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797965988366839), [correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797966010246159)). No regularity, connectivity or arc-transitivity assumption is necessary for positivity.

## Exact deletion formula

Write W=J(u,v)+J(v,u). It is the number of spanning directed words in which the pair u,v is adjacent, allowing either direction on *that pair only*. Removing the adjacent pair leaves either a Hamilton path P on the complementary tournament R, or a permutation P with exactly one bad consecutive transition where the pair was removed. The two cases are disjoint and recoverable from the word.

For a Hamilton path P=(x_1,...,x_k), write a_i=1[x_i→u], b_i=1[x_i→v]. Inserting the pair (in either order) at the beginning gives 2-a_1-b_1 possibilities, at the end gives a_k+b_k, and at gap i gives a_i(1-b_{i+1})+b_i(1-a_{i+1}). Telescoping the endpoint contributions leaves exactly

    2 + sum_i ((1-a_i)b_{i+1}+(1-b_i)a_{i+1}).

Thus let X count, over all Hamilton paths P of R, the marked consecutive transitions x→y with u→x,y→v or v→x,y→u (each qualifying orientation counted). Let Y count all permutations of R with exactly one bad transition x,y and with x→u,v→y or x→v,u→y (again each orientation counted). Then

    W = 2 H(R) + X + Y >= 2 H(R) >= 2.

The empty complement has W=2 and H(empty)=1 by convention. The n=3 case has W=2 always. Equality W=2H(R) holds precisely when neither additional family is present. A transitive tournament with adjacent named pair attains it at every order. Y is essential: a joined path can have a bad seam after deletion; for the extreme pair of a transitive four-tournament, H(R)=1, X=1, Y=1 and W=4.

Independent direct enumeration across all labeled tournaments of orders 3,4,5 and all unordered pairs: 10,648 pair tests, all exact; X positive in 8,408, Y positive in 6,168. The proof above is unrestricted in order.

## Simultaneous block generalization

For a marked subset S of size s>=2, allow all internal permutations of S, retaining every external arc of T. Count spanning paths containing the whole subset as one consecutive block (internal arcs unconstrained). For a complement path P put a_i(z)=1[x_i→z]. Summing over the s(s-1) distinct first and last sites, with (s-2)! internal arrangements for each choice, gives

    s! + (s-2)! sum_{i,z != w}(1-a_i(z)) a_{i+1}(w)

valid insertions. As before, add the words obtained by inserting the block at the unique bad gap of a one-bad-transition complementary permutation. Hence the block weight is at least s! H(T-S), sharp for a contiguous section in a transitive tournament. This is not an assertion that one fixed internal orientation realizes every insertion.

## Consequences for reconstruction

For each directed edge u→v, its Hamilton-path usage is J(v,u), by cutting at that edge; reversing the pair uses J(u,v). Let two candidate tournaments give the same named J and the same vertex start-minus-end path imbalance vector. The difference of their used-arc flows is a circulation on the differing pairs, oriented as in the first tournament, of weight W. All these weights are now strictly positive for arbitrary tournaments. Every differing edge lies on a directed cycle; no bridge is possible. For vertex-transitive tournaments the imbalance vanishes in both candidates, so equal total H is not needed.

Given J and the imbalance vector, if all unresolved edges form a forest, leaf elimination reconstructs them uniquely: the single missing weighted term at a leaf must equal its residual charge; then remove that leaf. More generally reading an arbitrary feedback edge set is sufficient, using at most cycle rank many binary reads on the unresolved graph. On a connected unicyclic residue, an ambiguity has to use its entire cycle, with a common W on each edge and a consistent directed cyclic orientation. Unequal weights on the cycle preclude any ambiguity even without an extra read. The formula W>=2H(T-{u,v}) is a quantitative positive-capacity certificate, not a claim that J alone is injective at all orders.

## Archive crossings

* [Tetrahedral prime-ending braid chambers](https://github.com/eliottcassidy2000/math/blob/92d624919e7cc19415c07463eef89804c64b764e/05-knowledge/results/prime_ending_braid_wheel_magic_ghost_20261209.md): closed-word divergence and positive circulation forced the strong four-vertex tournament; the present insertion formula removes the missing positivity hypothesis for the Hamilton-path flow.
* [Square-sum 15 endpoints and 343-site clock](https://github.com/eliottcassidy2000/math/blob/5c7c02f80604e60d0145f623c6cc757cc2cddd8a/05-knowledge/results/square15_endpoints_and_343_split_clock_20261209.md): deleting a terminal half-incidence is not the same as restricting a cycle. Here the Y term is the exact failed seam on deletion, separate from surviving good-gap insertions.
* [Wired moonshine open-leg square/hexagon Smith transport](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md): tree cuts force allocations, whereas one cyclic coordinate survives. Here positive named weights can even kill that unicyclic coordinate when the edge weights are unequal.

Scope: this establishes an all-order finite reconstruction certificate under a forest or unequal unicyclic residual condition, not a proof of the Chan-Pak conjecture, Erdős #151, or a general absolute-shtuka comparison.
