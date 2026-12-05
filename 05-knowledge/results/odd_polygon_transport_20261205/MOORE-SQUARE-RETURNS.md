# Overnight pass 1: Moore square returns without the binary hypothesis

This sharpens the [triangle-or-square dichotomy](README.md) using the rooted matchings from the [Moore square-sum chart](../moore57_thirteen_20261125/MOORE-CHART.md) and the exact address-vs-observation distinction in the [transpose and knight probes](../chess_transpose_39_right_triangle_20261205/README.md). For the branch-permutation formalism see [Ibrahim et al.](https://doi.org/10.3390/axioms15050332); this is not a claim that degree 57 has been settled.

## Short relative-return clique bound

**Theorem.** Let \(\mathcal S\) be a sharply transitive bank of \(n\) permutations of an \(n\)-element address set: for any \(x,y\) exactly one member sends \(x\) to \(y\). Draw a good edge between \(P,Q\) when \(P^{-1}Q\) squares to the identity. Every good clique in this graph has size at most \(2^{v_2(n)}\).

**Proof.** Left-normalize by any member of the clique. The normalized clique contains the identity, and its nonidentity elements are involutions. Every pair has involutive relative product, so the generators commute. They generate an elementary abelian 2-group. On any orbit of that group, the clique members send any chosen address to distinct images; thus every orbit size is a power of two at least the clique size. Let \(2^a\) be the least power of two at least the clique size. Every orbit then has size divisible by \(2^a\), so \(2^a\mid n\). This requires neither that the group be transitive nor that the other members of the bank be involutions. There is no larger universal clique bound from sharpness alone: regular translations on \((\mathbb Z/2)^{v_2(n)}\times \mathbb Z/(n/2^{v_2(n)})\) have a clique of the asserted size. \(\square\)

## Every anchor pair has at least 162 long square routes

In a rooted diameter-two Moore graph, fix two distinct branches \(i,j\), identify their \(d-1\) leaf addresses by their direct matching, and let \(P_k\) transport from \(i\) to \(j\) via branch \(k\). The identity and the \(d-2\) relays together are sharply transitive by uniqueness of the common neighbor. The relative permutation \(P_\ell^{-1}P_k\) is the return round the square of branches \(i,k,j,\ell,i\). It is fixed-point-free because the physical graph has no quadrilateral. It is short precisely if all its cycles have length 2, otherwise some physical lifted square has length at least 12. A lifted polygon need not be induced.

At degree \(57\), any clique of good pairs has at most \(8\) members, since there are \(56=8\cdot7\) leaf addresses. Apply Turán to the **55 relay permutations alone**, not the whole bank including the direct matching. The most good edges possible in a \(K_9\)-free graph on 55 vertices belong to the complete 8-partite graph with seven parts of size 7 and one of size 6. So for every anchor pair there are at least
\[
7\binom72+\binom62=\mathbf{162}
\]
long square routes. On the full 56-element bank the same argument gives at least 168 long routes (triangles or squares). Thus if \(b\) triangle relays at the anchor are long, the local long-square lower bound is \(\max(162,168-b)\). In particular the all-binary-triangle case actually forces 168 long squares, replacing the earlier conditional bound 48.

At any root there are \(\binom{57}{2}\) anchor pairs. Each unoriented square of four branches is seen twice, once per opposite anchor pair. Hence at least **129,276 distinct square routes in each root chart** have a lifted polygon of length at least 12. If \(T,S\) count long triangle and square routes, respectively, then \(3T+2S\ge 268,128\). These are counts of branch routes at a fixed root, not new pairwise disjoint cycles in the whole graph.

## A stricter test involving the full orbit lengths

For a bad pair \(P,Q\), normalize to \(\mathrm{id},B=P^{-1}Q\). Each common good neighbor \(A\) is an involution and satisfies \(ABA=B^{-1}\). It carries a \(B\)-cycle to another cycle of the same size and cannot carry one to itself: on such a cycle, \(A\) and \(B^{-1}A\) are two reflections differing by a one-step rotation. One of the two then fixes a point (in odd length both do), contrary to sharpness. As \(A\) is an involution, it pairs the \(B\)-cycles of each length. Thus:

* If any cycle length occurs an odd number of times in \(B\), this bad pair has **no** common good neighbor.
* If a length \(h\) occurs \(m_h\) times, the number of common good neighbors is at most \(h(m_h-1)\). Fix one starting point on that length and use sharpness on its images in the other \(m_h-1\) cycles.

This can be tested even in partial banks. A single 56-cycle relative return, for instance, has no common good neighbor. If an extremal 55-relay graph actually had just 162 bad pairs, its good graph would have the balanced 8-partite form and each bad pair at least 48 common good neighbors. The orbit test would force every such bad relative return to have a uniform cycle length 4 or 7: mixed lengths give a stratum of size at most 28, and the even-multiplicity uniform possibilities at length at least 3 are \(4,7,14,28\), of which \(14,28\) cannot supply 48. This is a further condition on equality, not an assertion that equality can be attained.

## Controls and a local countermodel

The [exact replay](moore-bank-replay.js) checks the Petersen graph from disjoint duads and Hoffman–Singleton from coupled pentagons and pentagrams:

| Graph | Root/anchor banks | Triangle return types | Square return types |
|---|---:|---|---|
| Petersen | 30 | \(2\) throughout | no such routes |
| Hoffman–Singleton | 1,050 | \(2+2+2\) throughout | \(3+3\) throughout |

There are ten square routes per Hoffman–Singleton anchor. Once its triangle returns are involutions, all ten must be long even without checking their exact types: commuting distinct fixed-point-free involutions whose product is fixed-point-free would give free 4-orbits on six addresses. Derangement and the structure of the alternating union of two matchings then force \(3+3\).

To test how far one can push a *single* degree-57 bank, put its addresses on a round-robin polygon with 55 sites plus one distinguished address \(\infty\). At each \(t\bmod55\) use the involution \(A_t\) exchanging \(\infty,t\), and reflecting all remaining \(x\) to \(2t-x\bmod55\). Together with the identity these form a sharply transitive bank, since each unordered finite pair has exactly one midpoint mod 55 and each \(\{\infty,t\}\) has its own matching. For \(s\ne t\), the two products at \(\infty\) give \(2t-s\) and \(2s-t\), distinct because \(3\) is invertible mod 55. Thus all **1,485** square routes are long even though every triangle return is binary. This is only a local bank, not a compatible set of banks across a Moore chart. It shows where the proof must go next: propagate the relative-cycle restrictions across overlapping anchor pairs, rather than trying to contradict sharp transitivity of one bank alone.
