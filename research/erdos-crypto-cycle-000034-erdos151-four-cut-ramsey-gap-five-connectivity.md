# Cycle 101/223 — 000034: Erdős 151 four-cut closure at Ramsey gap five

Pinned 000034 title inspires keeping three named binary constraints instead of a scalar. Independent graph mathematics, extending our previous Ramsey-gluing theorem (cycle033). The actual 4-cut proof uses a complement-alternation mechanism on the C4/C5 side.

**Theorem.** Let G be an inclusion-minimum counterexample to Erdős #151, with b=beta(G), n=R(3,b+1), Delta=R(3,b+1)−R(3,b). If Delta>=5 then G is 5-vertex-connected. If Delta=4, every 4-cut isolates one degree-four vertex v, its neighborhood S is independent, the other side B has n_B=N(b−1), beta(B)=b−1, and the separator deficits there obey D_B(J)>=|J|−1 for every nonempty J, with all singleton deficits zero. This is stronger than the previous general separator bound at k=4. No assumption that a minimum counterexample exists.

## Prior inputs
From [cycle033](https://github.com/eliottcassidy2000/math/commit/98ed07a1dc53aec1cec3dd9655467253ebd9e7d6), G is 3-connected, is 4-connected if Delta>=4, and minimum degree>=Delta. For separator S of size k and nonempty anticomplete sides V_i, let a_i=f_i(empty), a=sum a_i, M=max a_i, sigma=sum(N(a_i)−n_i), delta=beta(G)−a. Then k>=sigma+(a−M)+3delta+1. At delta=0 every singleton has a loss-bearing side, and sigma>=1. By [prior modular reduction](https://github.com/eliottcassidy2000/math/commit/5be1522e4293643c256b7f742a362b2cb248bfbf), no proper module of G contains an edge. Use N(1)=2,N(2)=5.

## Four-cut at Delta>=4
Take k=4. Since a−M>=1, delta>=1 gives a contradiction; thus delta=0 and sigma+(a−M)<=3. In particular a−M<=2.

Any side with a_i=1 is a singleton. Indeed n_i<=2. If it has two vertices, their edge would have to be globally maximal to stop both from being selected with S empty. But each must have >=3 neighbors in the four separator vertices, because min degree>=4. They have a common neighbor and the edge is not maximal. Contradiction. Thus each mass-one side consumes one unit of sigma.

Three or more sides are impossible: since a−M<=2 there would have to be exactly three sides with the two smaller masses one, consuming sigma>=2 and making sigma+(a−M)>=4. We are reduced to two sides, of smaller mass either1 or2.

### Mass one
The mass-one side is just v. Let the other side have mass a_B=b−1 and slack sigma_B. Now n=n_B+5=N(b)+1 and n_B=N(b−1)−sigma_B, so Delta=N(b)−N(b−1)=4−sigma_B. Since Delta>=4, equality forces Delta=4,sigma_B=0. Any singleton blocker on B would give n_B+1<=N(b−1), impossible. Hence all singleton deficits come from v, which means every v-s is a global maximal edge. Since v has precisely the four neighbors S, S is independent. Then D_v(J)=1 for all nonempty J. Delta of the safe-set state is zero, so D_B(J)>=|J|−1, and D_B(singletons)=0. Induction also gives beta(G[B])=a_B.

### Mass two: completely excluded
The smaller side C has mass2. The general tariff forces sigma=1 exactly; thus n_C is 4 or5.

We use a small explicit graph census: on 4 vertices the only graphs of safe-set beta<=2 are 2K2, P4, C4; on 5 vertices it is C5 alone. This is checked by enumerating all 64 and1024 edge masks and all vertex subsets, computing maximal cliques directly. Counts of labelled qualifying graphs are 3,12,3 and12 respectively. Since beta(G[C])<=a_C=2, this exhausts possibilities.

If C=C5, every edge must be globally maximal, since deleting any one edge of C5 as a constraint allows a three-vertex safe set. For each vertex, degree>=4 forces at least two neighbors in S (internal degree2). Maximal edges require disjoint external neighbor sets, hence exactly complementary two-subsets of S along every cycle edge. An odd cycle cannot alternate a set and its complement. Thus C5 is impossible.

It remains n_C=4, which consumes all sigma so B has no singleton blocker. For 2K2, every internal endpoint has at least3 separator neighbors, making both edges nonmaximal globally. Thus all four vertices can be selected with S empty, contradiction. For P4, leaf edges likewise have a common separator neighbor (at least3+2>4); at most the middle edge stays maximal, permitting three selected vertices, contradiction.

For C4, each site has at least2 separator neighbors. The globally maximal edges of C4 must contain a perfect matching: otherwise they are pairwise intersecting and have one common vertex, so the other three would be safe with S empty. Along each of those matching edges, external neighbor sets are exactly complementary 2-subsets of S. Fix any s∈S. Exactly two C4 vertices are nonadjacent to s (one per matching edge). If those two form an edge, their external neighbor sets both have size2 inside the same three-element S\{s}, so they share another separator neighbor and their edge is not globally maximal. If nonadjacent, even simpler. Therefore the two nonneighbors together with s are a safe choice for every global constraint meeting C: no clique can contain s and either of them, and their own pair is not a global maximal edge. It follows D_C({s})=0 for every s. But B has no singleton blocker either, contrary to delta=0. The mass-two case is closed.

This establishes the theorem. In particular the 4-cut obstruction, like the 3-cut obstruction, now forces an exact small Ramsey increment and a singleton independent-neighborhood side. The unrestricted #151 remains open.

## Replay
For n=4,5 generate every undirected adjacency bitmask; enumerate each subset Q with all pair edges present and no vertex outside Q adjacent to all Q, excluding singleton Q. Enumerate subsets X avoiding all Q and retain graphs whose maximum |X|<=2. In n4 degree profiles 1111 (3),1122 (12),2222 (3), all triangle-free. In n5 22222 (12), all triangle-free. These degree profiles uniquely determine the named graph types. The proof above covers every separator adjacency without finite enumeration of the larger side.

## Historical roots
- [March full cycle-spectrum / path-profile S71](https://github.com/eliottcassidy2000/math/commit/bf57bc81845285bf19b15582dde9502bbdbd4041): C4 versus C5 is not a numerical echo here; odd complement alternation forbids a physical side.
- [June odd-cycle HYP3594](https://github.com/eliottcassidy2000/math/commit/b9d29da1ba69a9e1a4cdd9a1b61674146c035ed6): opposite parity register survives around a cycle precisely when cycle parity allows it.
- [November Ramsey cascade THM4859](https://github.com/eliottcassidy2000/math/commit/418329f059cf1e4a323deed670c4aaebf90780e3): low-rank exceptional branches require exact small-carrier analysis before extrapolation.
- Peer Hardy's named integer defect and Hadamard's T-join matching repairs inspire the use of actual maximal-edge matching rather than a scalar degree estimate; related [positive matching-grid budget](https://github.com/eliottcassidy2000/math/commit/db58e5432e21019cbe82852cfdecb0d569fc1107). The underlying Ramsey gluing input was cited and verified in cycle033.
