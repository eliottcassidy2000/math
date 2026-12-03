# Exact fixed versus adaptive covariance in folded score sectors

This strengthens the [closing-arrow reconstruction theorem](https://github.com/eliottcassidy2000/math/commit/a73e61aeea7fef92953d3a84edef610d8bf08fe3). Its inputs are closing-arrow comparison means and the two marked score views, not an inventory with the endpoint class labels already given. Active reflected pairs are represented by the edges of an ordinary multigraph M; the marked score determines the divergence up to sign. Reversing every active edge exchanges the two views.

## Fixed covariance: exact lower bound at zero divergence

Write orientations as binary vectors against arbitrary reference directions. The sign of a pair covariance reads the XOR of two active orientation bits, up to a known sign. At zero divergence all feasible orientations are Eulerian, and reflection identifies x with x+1. In a nonempty feasible zero sector the set of differences between feasible orientations is precisely the full binary cycle space C(M). Indeed every difference is an even edge set. Conversely, if Z is any even edge set, its complement is even because M is Eulerian. Orient both pieces Eulerian and reverse only Z, realizing that difference.

A fixed panel is therefore injective on reflection orbits exactly when its kernel intersects C(M) in the span of 1. If β is the cycle rank, β−1 queries are necessary. They suffice: fix a spanning forest, choose an anchor chord, and compare all other chord signs with it. With either global choice, the remaining signs in the forest follow by conservation at the leaves. This is an all-size exact fixed bound, not only a worst-case example. For the empty active graph the answer is zero.

An even-support sign product is constant across this sector exactly when its support is a cut (over F₂). If terms are written as arithmetic signs, this tells exactly which even-support products of the realized comparisons the scores already force.

## Nonzero divergence: feasibility of differences is cut-controlled

Align the sign of the nonzero divergence d. An edge set Z occurs as a difference iff it is even and M−Z admits an orientation with divergence d: the arrows on which two orientations differ must balance on their own; conversely combine an orientation of the residual graph with either Eulerian orientation of Z. Equivalently, for all vertex subsets S one must have
\[
\left|\sum_{v\in S}d(v)\right|\le |\delta_{M-Z}(S)|.
\]
The parity conditions are inherited, since removing an even Z does not change vertex degree parity. To see sufficiency, match each residual edge to one of its endpoints as tail, with demand (deg(v)+d(v))/2. Summing demands over S leaves enough slots for every edge internal to S by the cut inequalities, which supplies the Hall condition. Hence fixed-panel failure is an actual feasible difference in its binary kernel, not simply a dimension calculation.

There is nevertheless an exact *linear span* theorem at any d. Choose one feasible orientation T and let M_var contain the edges inside its directed strongly connected components. These are precisely the edges whose orientations can vary in the fibre: each belongs to a directed cycle, and any disagreement with T is an Eulerian directed edge set in T and decomposes into such cycles. Realizable differences span the entire cycle space of M_var. For a proof, every edge of M_var belongs to some directed cycle of T, so summing these supplies a strictly positive integral circulation. An arbitrary binary even set can be lifted to a signed integral circulation by orienting its undirected cycles. Add a sufficiently large *even* multiple of the positive circulation; the resulting nonnegative circulation decomposes into directed cycles and has the original mod-2 support. Each of those directed cycles by itself is a legal flip in T. Therefore **a sign product is constant iff its support, restricted to M_var, is a cut of M_var**. Fixed edges can contribute a fixed sign but no variability. This does not imply every element of the cycle space is a feasible single difference at nonzero d.

A useful exact nonzero case: let M be Eulerian and let d be +2 at s and −2 at t, with an edge st. A residual even graph puts s and t in the same component iff it can realize d, since every nonempty cut of an even graph has size at least two. Every unavailable even Z therefore contains st. A two-dimensional binary kernel cannot have all three nonzero vectors containing st, since adding two cancels that edge. This gives β−1 necessary fixed readings, even allowing comparisons with an extra score reference. The same β−1 chord-comparison upper bound works: these readings recover all literal orientations up to full reversal, and at nonzero d only one sign aligns. More generally this upper bound works for any nonzero d on an Eulerian M.

## Literal order-ten realization and a finite census

On the path 0 through 9, let active reflection pairs be ((i,9−j),(j,9−i)), for 0≤i<j≤4, and put opposite signs on each pair. Set all other free tiles forward. The active graph is K5 and its regular orientations give 12 line orbits at zero divergence, all sharing the two marked score vectors and the comparison means. Its cycle rank is six, so five fixed covariances are necessary. Four adaptive comparisons attain the 12-leaf information bound. Taking lexicographic K5 edge numbers 0,…,9 and normalizing edge 0 to bit 0, an edge query means comparison with edge 0:
\[
1:\big(4:(5:(76,556),\,7:(284,668)),\
2:(5:(4:(202,410),\,7:(298,682)),\,6:(4:(806,918),\,7:(326,710)))\big).
\]
Every leaf is the actual orientation mask. Both endpoint Hamiltonian-path counts were checked by independent traversal and subset DP. In leaf mask order they are
76 (7251,9343), 202 (7631,9681), 284 (7357,9401), 298 (7789,9823), 326 (8079,9883), 410 (7069,9289), 556 (7085,9179), 668 (7315,9369), 682 (7903,9875), 710 (8023,9937), 806 (7593,9595), 918 (7185,9227).
All pairs differ even unordered, so this ambiguity reaches actual endpoint classes, not just path labels. It does not survive a decoder that is already given those endpoint Hamiltonian-path counts.

The independent audit enumerates all 291 signed K5 divergence sectors and verifies the residual criterion on 297,984 (d,Z) pairs. It also exhausts fixed covariance panels (minimum set cover of differences) and adaptive decision trees (optimal splitting on remaining orientations). The uniform query model here is **pair covariances of active edges only**, with no standalone sign observation via a score-channel comparison.

| Orientations/orbits | Signed sectors | Fixed | Adaptive |
|---:|---:|---:|---:|
| 1 | 120 | 0 | 0 |
| 2 | 60 | 1 | 1 |
| 4 | 60 | 2 | 2 |
| 8 | 30 | 4 | 3 |
| 14 | 20 | 5 | 4 |
| 12 (zero sector) | 1 | 5 | 4 |

For the 14-orientation sectors, the exact fixed value also follows from the nonzero source/sink theorem above (their d has one +2 and one −2). If covariance with a score coordinate is allowed as a query, the eight-orientation row improves to three fixed readings; no other row changes.

Disjoint copies of the regular K5 construction can be embedded in the order-10k charts. They have 24^k/2 literal line orbits, fixed cost 6k−1 and an adaptive construction using at most 5k−1: learn each block up to its own reversal in four queries, then use k−1 cross comparisons to align directions. For two blocks the lower bound ceil(log₂ 288)=9 matches the adaptive construction, versus eleven fixed readings.


## Three blocks meet the information bound too

For three blocks (order 30) the state count is 6,912. The audit builds and independently replays a depth-13 tree with 6,912 singleton leaves, using only covariances of pairs of active edges. The lower bound is ceil(log₂ 6912)=13. Compare 17 fixed readings. The generator uses indexed bipartitions from the 435 possible edge pairs, discards a split if either child cannot fit in the remaining depth, tries the most balanced eligible split first, and checks every emitted leaf. This avoids distributing a 13,823-node literal tree. The search found the tree without backtracking (6,911 internal nodes visited), but only the replay is needed for the upper bound.

Concatenating groups of three with a final group of size one or two gives the general adaptive upper bound
\[
14\lfloor k/3\rfloor+5(k\bmod3)-1,
\]
reducing the coefficient from 5 to 14/3. Together with ceil(log₂(24^k/2)) this supplies exact adaptive depth at k=1,2,3,4,6,7,9. These block claims are about reconstruction of literal line orbits; distinct endpoint classes were certified only for the twelve order-ten orbits.
