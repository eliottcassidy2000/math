# Exact directed-triangle distance inside a tournament score polytope (rotation 219)

Source [219 polyhedron diameter](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000219-polyhedron-diameter-bound/README.md), as inspiration for a different, combinatorial distance problem. Independent proof; not a claim about general polyhedral diameter.

Fix the **named** score vector of a tournament. Form its switch graph, with an edge for reversing a directed triangle (all other arcs fixed). For two tournaments T,U of that score vector let D consist of their differing edges, oriented as in T. It is Eulerian because every vertex has the same outdegree in T and U. Let c(D) be the largest number of cycles in any partition of the edges of D into simple directed cycles, c(empty)=0. Then

    distance(T,U)= |D| - 2 c(D).

This formula gives both the shortest-route witness and the lower-bound certificate. In particular it is not the Hamming metric, nor a scalar score-distance metric (which vanishes identically on this fiber).

**Upper bound.** A length-l directed simple cycle of a tournament can be reversed using l-2 directed triangle flips, changing no off-cycle edge in the final board. Use chord 0--2 between the first and third vertices. Depending on its orientation, first reverse the triangle on 0,1,2 then the shorter cycle along 0,2,...,l-1, or first the shorter cycle then that triangle. Both are directed at the required step and the chord is reversed twice. Induct on l with l=3 trivial. Choose a maximum-cycle partition of D and reverse each cycle in turn: earlier cycles have no final effect on the edges of later cycles. This costs sum(l-2)=|D|-2c(D).

**Lower bound.** Let F(D)=|D|-2c(D) relative to fixed target U. On flipping a directed triangle of the current T, let k of its 3 arcs belong to D. Then |D'|-|D|=3-2k. Compare a maximum cycle partition of D with a partition after the flip:
- k=0: add the converse directed triangle disjoint from every old edge. c' >= c+1.
- k=1: replace the removed arc in its cycle by the oppositely traversed two-arc path of new differing arcs. The resulting directed closed walk splits into at least one simple cycle, so c' >= c.
- k=2: the removed arcs form a directed two-edge path. If in one simple cycle, they are consecutive and can be shortened by the new edge. If in two cycles, remove them and join the remaining paths by the new edge, making a directed closed walk (split if needed). c' >= c-1.
- k=3: remove all three arcs. At most three old cycles touched. If all three lie in separate cycles their remainders form a nonempty Eulerian digraph, hence at least one cycle remains after decomposition. If at most two cycles touched, simply retaining all untouched cycles suffices. c' >= c-2.

Thus F(D') <= F(D)+1 in every case; reversing the switch gives the reverse inequality. Since F(empty)=0, any route costs at least F(D). This proves equality.

**Exact scope and controls.** Because simple directed cycles have lengths between3 and n, ceil(|D|/n)<=c(D)<=floor(|D|/3). In particular the shortest cycle-switch distance is at least ceil(|D|/3) and at most |D|-2ceil(|D|/n), for nonempty D. If D itself is a single l-cycle, the distance is exactly l-2; the marked cycle is not replaceable by arbitrary sparse local reversals. In a regular odd tournament and its converse D is the entire tournament, so these bounds apply with |D|=n(n-1)/2; triangle-decomposition existence reaches the smaller cost.

Computational replay: all named score fibers at n3,4,5, BFS inside each fiber and independently maximum cycle decomposition by subset recursion (choose a fixed remaining edge and enumerate cycles containing it). Number of score vectors:7,38,291. All ordered pairs including identity:10,152,7736, zero discrepancies. Maximum distance across those fibers:1,2,4. This tests the formula rather than inferring it from those values.

Archive roots: [score balance transport](https://github.com/eliottcassidy2000/math/commit/c9c3dcb699502092b8df3ccf0854189968174671), [primitive closed periods](https://github.com/eliottcassidy2000/math/commit/0b73f6707db33abf46630a4c7e9f14785ddc9d94), [marked tetrahedral closure](https://github.com/eliottcassidy2000/math/commit/6c5f640f41dbb0be522619ee7a5262c9d9526837). Hardy/Littlewood's balance radius concerns changing score vectors; this metric concerns motion *within* one named score fiber. The maximum decomposition is an essential witness not determined by the score vector itself, as in Shannon's distinction between named partners and coarse counts. No unrestricted Chan-Pak construction is proved.
