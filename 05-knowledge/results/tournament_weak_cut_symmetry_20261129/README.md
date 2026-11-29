# Bridge-anchored tournament symmetry, with a double-digit census

**All-order results.** The sorted score sequence detects every one-arc vulnerability. Its internal weak cuts are unique and nested, its critical arcs are fixed pointwise, and the remaining automorphisms form an exact product of pointed-cell automorphism groups. Diameter two forces a particularly simple two-anchor template, without determining the symmetry of the residual core. Separately, the [pure-symmetry classification](PURE.md) proves the exact all-order series \((1+z+z^3+z^5)/(1-z^2-z^6)\).

## 1. Read the seam scaffold from scores

Let \(T\) be a strong tournament of order \(n\ge3\). Let \(d_1\le\cdots\le d_n\) be its sorted outdegrees and put
\[
             \ell(k)=\sum_{i=1}^k d_i-\binom{k}{2}\quad(1\le k<n).
\]
In any tournament the outgoing size of a cut \(U\) is exactly
\(\sum_{u\in U}d^+(u)-\binom{|U|}{2}\): the subtracted internal contribution is one per pair. Thus \(\ell(k)\) is the minimum outgoing cut size at order \(k\), attained by taking the bottom scores. No existence theorem for score sequences is needed. See [Kannan–Tetali–Vempala](https://pdodds.w3.uvm.edu/files/papers/others/1997/kannan1997.pdf) for the broader structure of score fibers and cyclic triangle moves.

A nonempty proper set \(U\) is *weak* when it has a single outgoing arc, its *critical arc*. An arc deletion breaks strong connectivity exactly when it deletes the only exit from one such \(U\). The minimum of the \(\ell(k)\) is the arc-connectivity. The [component-boundary criterion](../metagraph_component_condensation_20261129/README.md) says precisely these strong tournaments occur on the other end of a complement line from a reducible class. This is about a strong bridge **inside a tournament**, not a bridge of the black metagraph itself.

### Rule A: internal weak cuts are canonical; only the ends can branch

Every size \(k\) with \(\ell(k)=1\) has precisely the bottom-\(k\) sets obtainable by choosing among ties. For \(2\le k\le n-2\), the boundary cannot be tied. If it is, choose two such cuts \(A+x,A+y\) differing at the boundary, and let \(D=V\setminus(A\cup\{x,y\})\). Both \(A,D\) are nonempty. Rename \(x,y\) to have \(x\to y\), spending the sole exit from \(A+x\). Now \(A\) can leave itself only by an arc to \(x\), needed for strong connectivity; \(D\) can receive an arc only from \(y\), also needed. These are two exits from \(A+y\), contradiction. So each internal weak cut is a unique lower score prefix. These cuts make a single nested chain.

The singletons that are weak have score 1; when \(n\ge4\) there are at most two. Indeed three such vertices would exhaust their exits internally, forming a triangle with no way to leave; four already require more internal arcs than their score budget. The dual bound holds at size \(n-1\). If there are two extreme candidates on one side, their mutual arc distinguishes them, so no automorphism can swap them. All weak sets are therefore invariant under every automorphism for \(n\ge4\). Their unique exit arcs are fixed pointwise. The directed triangle is the exceptional order where the three weak exits rotate.

There is a second way to build this whole stratum. Reverse a critical arc of a strong tournament and it becomes an ordered join. Conversely, in a reducible tournament, reversing an arc from a vertex of the **first** strong component to one of the **last** gives a strong tournament for \(n\ge3\); any other reversal across components leaves an extreme join cut intact. In the stated case the first-to-last reachability survives the lost direct arc: use an intermediate component, or another site reached within one of the two nonsingleton extremes. The reverse arc links back, and the original components are internally strong. Thus the reducible component grammar also gives candidates for the entire critical-arc stratum, with one marked vertex in each extreme. A tournament with several critical arcs can occur from several such marked joins.

### Rule B: freeze all bridges and solve symmetry separately on the cells

Partition the vertices by their membership vectors in the family of weak sets. Keep each cell's internal tournament, with every critical endpoint individually marked. For different cells a separating cut specifies every cross arc: it points into the cut unless it is that cut's recorded exception. Thus the cut membership data, bridge contacts, and pointed cells completely reconstruct \(T\). Moreover for \(n\ge4\)
\[
                \operatorname{Aut}(T)
          \ \cong\ \prod_{X\ {\rm cell}} \operatorname{Aut}(T[X];\ {\rm fixed\ marked\ vertices}).
\]
An automorphism must fix all cuts and marks. Conversely independently chosen local automorphisms preserve every cross orientation and so glue to a global one. This is an exact group factorization, not just a bound on its order.

Converse changes the score order to its reverse complement and sends a cut \(U\), via an anti-isomorphism \(\alpha\), to \(V\setminus\alpha(U)\). It reverses the exception. Pair the internal cuts by complementary sizes; when there are two extreme singletons, the direction of the arc between their vertices fixes which one matches which co-singleton. A self-converse test is therefore: reflect the marked cut diagram, then check the pointed cell tournaments against the converses of their candidate partners. Cross arcs are already determined, so these tests suffice. Do not collapse cells with the same scores or erase their markings.

A useful bridge between this picture and the marked path model: every critical arc belongs to every spanning cycle. Hence there are at most \(n\) distinct critical arcs. Furthermore no weak strong tournament of order \(n\ge4\) can have every tiling symmetric: the rotation by two from two consecutive cuts of a spanning cycle would be an automorphism moving every vertex, contrary to the fixed bridge endpoints. The [full proof](PURE.md) also deals with strong tournaments with no weak cuts, using a path transposition in the odd case and a switched alternating spanning cycle in the even case.

## 2. Diameter versus score, and genus versus rank

For a weak cut \(U|V\) with unique exit \(a\to b\), every shortest path from \(u\in U\) to \(v\in V\) crosses precisely at that arc:
\[
  \operatorname{dist}_T(u,v)=\operatorname{dist}_{T[U]}(u,a)
                           +1+\operatorname{dist}_{T[V]}(b,v).
\]
No shortest path repeats the unique exit; after the exit it cannot return to \(U\) and still end in \(V\). Distances appearing on the right are finite by strong connectivity and the same argument. An internal weak cut therefore forces diameter at least 3.

**Diameter-two classification within this stratum.** At \(n\ge4\), a weak cut of a diameter-two tournament must be at an extreme. Up to converse take a vertex \(b\) of outdegree one, beating only \(a\). To reach its other targets within two steps, \(a\) must beat every other vertex. Hence the whole tournament is
\[
                       a\longrightarrow X\longrightarrow b,\qquad b\longrightarrow a.
\]
This wrapper has diameter two exactly when \(X\) has diameter at most two (allow a singleton for order three). In fact a path of length at most two between core vertices cannot use \(a\) or \(b\) as an intermediary. In the case \(n\ge4\) the core is strong and has at least three vertices. The anchor scores \(n-2,1\) are unique, so the wrapper has exactly the core's automorphism group and is self-converse exactly when the core is. The wrapper has a unique critical arc \(b\to a\): every other arc has an alternative directed path, for an internal core arc use \(x\to b\to a\to y\); for \(a\to y\) or \(x\to b\) use a core in-neighbor of \(y\) or out-neighbor of \(x\), respectively.

Here is an explicit separation at order nine. Wrap two regular cores on \(\mathbf Z/7\mathbf Z\), with outgoing steps \(\{1,2,3\}\) or \(\{1,2,4\}\). A regular tournament has diameter at most two: if \(v\to u\) and there is no \(u\to w\to v\), then \(v\) beats every out-neighbor of \(u\) as well as \(u\), contradicting equal scores. Both wrappers therefore have diameter two, score sequence \(1,4,4,4,4,4,4,4,7\), and the same two weak cuts sharing the same bridge. The automorphism orders are respectively **7 and 21**, and the Hamiltonian path counts are **2163 and 2205**; the short [exact replay](wrapped_cores.py) enumerates the core automorphisms and independently counts paths.

This is a concrete contrast with [Hoffman–Singleton's diameter-two Moore equality](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf). In an undirected regular Moore graph the degree-\(d\) radius-two budget \(1+d+d(d-1)=d^2+1\) is saturated, so distinct nonbacktracking slots cannot collide. In the tournament, slack one controls which **routes must funnel through one arc**, not uniqueness of routes in the remaining cells. The repo's [degree-57 projective-plane obstruction](../moore_57_offbranch_window_plane_obstruction_20261127/README.md) similarly requires actual transport compatibility after its numerical restrictions; the score argument does not transfer to the Moore construction.

For elliptic curves the comparably useful separation is geometric genus versus arithmetic Mordell–Weil rank: [11.a](https://www.lmfdb.org/EllipticCurve/Q/11/a/) and [37.a](https://www.lmfdb.org/EllipticCurve/Q/37/a/) both have genus one, but ranks 0 and 1 over \(\mathbb Q\). The [Park–Poonen–Voight–Wood model](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf) uses kernels of variable integer alternating matrices as a heuristic, not an identification of rank with genus. In our [signed tournament matrices](../tournament_24bit_overlap_and_pfaffian_recursion_20261129/README.md), reduction mod 2 actually forces maximal possible skew rank at each order (all off-diagonal entries are odd). So the tournament matrix's nullity is itself the coarse coordinate, and cannot recover the symmetry group. This analogy suggests conditioning on the cut scaffold first and studying variable pointed-cell symmetries within a fixed stratum. It gives no arithmetic rank bound.

## 3. Exact self-converse census through order ten

Fix one reversal involution \(\alpha\) on the labels (pairs, plus one fixed site at odd order). Every self-converse class has such a representative by Cauchy's theorem. All anti-involutions of a self-converse tournament are conjugate by its automorphism group: their order-two subgroups are Sylow, and an anti element that conjugates one to another can be multiplied on the right by the first involution to become an automorphism. Therefore the orbits of the label centralizer \(C_{S_n}(\alpha)\) on compatible orientations are exactly the self-converse classes, with no separate canonical labeling stage. Its generators swap one pair internally and interchange adjacent pairs. Burnside/orbit stabilizers also recover \(C_{\mathrm{Aut}(T)}(\alpha)\); the reflected tiling count is the number of \(\alpha\)-palindromic paths divided by that centralizer size, since each reflected tiling can be represented by such a path, with a free centralizer action. This applies the involution idea from the earlier tiling class work to actual tournament orientations, distinct from [Pfaffian parity on switching classes](../tournament_parity_cycle_type_threshold_20261129/README.md).

| Order | Self-converse classes | Strong | Strong with a critical arc | Among those: diameter two | Pure classes (all orders formula) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 2 | 1 | 1 | 1 | 2 |
| 4 | 2 | 1 | 1 | 0 | 1 |
| 5 | 8 | 6 | 5 | 1 | 3 |
| 6 | 12 | 9 | 6 | 0 | 2 |
| 7 | 88 | 79 | 38 | 2 | 4 |
| 8 | 176 | 162 | 63 | 1 | 3 |
| 9 | 2752 | 2661 | 631 | 20 | 6 |
| 10 | 8784 | 8599 | 1462 | 9 | 4 |

At order ten, among the 1462 weak strong *self-converse* classes, 1432 have trivial automorphism group, 20 have group order 3, and 10 have group order 9. The most common number of distinct critical arcs is two (1207 classes), even though a given arc can certify multiple cuts. This is an exhaustive census of **self-converse** classes, not of every tournament of order ten. The scaffold theorem applies to paired classes as well.

Connections to prior work: the [October paired-black quotient](../merged_metagraph_black_quotient_bridges_20261020/README.md) supplies the edge-orbit grammar and the earlier palindromic singleton/triangle stratum; the [November birth atlas](../chanpak_birth_atlas_metagraph_20261117/root/PROOF.md) supplies the closed/open path distinction and the one-back-arc core; the [component condensation](../metagraph_component_condensation_20261129/README.md) identifies reducible-to-strong ports and factors their cycle counts. The new classification separates sorted-score rigidity of the cuts, actual symmetry of the pointed cells, and pure symmetry across *all* path frames. In particular these are not equivalent tests.

## Replay

    g++ -std=c++17 -O3 -Wall -Wextra weak_reflect.cpp -o /tmp/weak-reflect
    /tmp/weak-reflect 10
    python3 -B pure_rotation.py 23
    python3 -B wrapped_cores.py
