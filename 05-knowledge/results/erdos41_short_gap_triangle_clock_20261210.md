# A growing short-gap clock for B₃ sets: Schur triples lift to triangles

Dec 10, 2026. [Erdős #41](https://conjectures.io/problems/erdos41-erdos-41) remains open. This is a finite joint-witness restriction, distinct from the [log-window crown budget](https://github.com/eliottcassidy2000/math/commit/c53ed5c33d1033699aa58bef269494679814d0f0) and from the fixed CRT mark test in the [discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796945293116739?thread_ts=1796855245.499679&cid=C0CR5PHT4LR). The modulus may grow arbitrarily; the bound depends on the **number of slots in the rescaled clock**, not on the modulus or on the location of the inputs.

Let A be a B₃ set of integers, with repetitions in the definition. For positive integers m,L, let S be any subset of [1,L] such that each t∈S occurs as a distance mt in A. A nonzero distance has a unique witness, an increasing edge in A, by B₂ (which follows by padding). Then:

1. **Triangle law.** For every ordered x,y with x,y,x+y∈S, the three witnessing edges are exactly the triangle on some a<b<c, with short edges of lengths mx,my in one order and long edge of length m(x+y). Thus the ordered Schur count of S is precisely twice the number of marked triangles. In particular if the chosen edges are internal to disjoint crowns, no Schur triple can mix crowns.
2. **Uniform half-cap.** If b=max S and [v,v+mb] witnesses it, define T to be the number of points of A in v+m{1,…,b−1}. Then
   \[
   2|S|\le b+1+2T,\qquad T\le (18b)^{1/3}.
   \]
   In particular |S|≤L/2+O(L^{1/3}) with no dependence on A or m. If the witness edges form a matching the exact cap is |S|≤ceil(L/2).
3. **Third-order sparsity.** The total ordered Schur count is at most \(2(18)^{1/3}\sum_{b\in S} b^{1/3}=O(L^{4/3})\), by applying the same midpoint bound to each long gap, not just the maximum. A model with approximately independent clock-slot occupancy of fixed positive density on an initial interval of proportional length would instead have an expected count of order \(L^2\). Thus true gap banks cannot exhibit that third-order decorrelation even below the half-cap. This does not rule out a continuous model of input sceneries: weak limits of the inputs alone do not determine slot occupancy.
4. **Sharpness and exact matching realization.** For every sum-free S⊆[1,L] and every m≥1, there is a finite B₃ set for which the *entire* short-gap spectrum up to mL is exactly mS, witnessed by disjoint pairs. Taking S={floor(L/2)+1,…,L} makes the coefficient 1/2 sharp. Sharpness here does not assert anything about the error term for unrestricted witnesses.

## Proof

For x+y=z, orient the edges for x,y upward and the edge for z downward. Their integer lengths sum to zero. Moving starts to the other side gives an equality of two ordinary three-term sums. The B₃ property forces equality of the head and tail multisets, so these three directed edges have equal indegrees and outdegrees at every vertex. There are no loops. The only balanced loopless directed multigraph with three edges is a directed triangle: a 2-cycle would leave a single unbalanced edge. This also rules out x=y. Conversely each triangle yields the two ordered pairs of its short gaps. This is an input-incidence identity, not a numerical Fourier density inequality.

Apply the triangle law with z=b. On the universe {1,…,b−1}, the sets E=S\{b} and b−E have size |S|−1, so their intersection has size at least 2|S|−b−1. For each x in the intersection the fixed long witness must have an intermediate vertex at v+mx or v+m(b−x). More precisely the set of x is contained in U∪(b−U), where U={u:v+mu∈A,0<u<b}. The same vertex may account for two ordered pairs; different vertices cannot account for the same ordered pair because the x-edge is unique. Consequently
\[
2|S|\le b+1+2|U|.
\]
The sharper exact statement is 2|S|≤b+1+|U∪(b−U)|. The coarse bound on T comes from the distinct \(\binom{T+2}{3}\) triple sums in an arithmetic progression of at most 3b terms, after translation and division by m. For a matching, the triangle law gives E∩(b−E)=∅ without needing to count points not on the chosen edges. The empty spectrum is immediate.

For the construction it suffices to take m=1 and then dilate. Put C=3L+1 and take the pairs {C·8^j,C·8^j+s_j}, one for each distinct s_j∈S. Between different pairs the gaps exceed L. In a three-term equality, all offset sums are between 0 and 3L, so equality fixes the offset sum and then fixes the base-8 occupancy count in each pair (digits 0,…,3). Cancel identical point occurrences. Any remaining choice discrepancy yields a relation among distinct s_j, with repeated coefficients allowed, of total absolute length at most three because a changed choice spends one slot on each side. Positive s_j exclude one-sided relations, equality of two distinct s_j is impossible, and a relation with three terms is exactly a Schur relation. Thus choices also agree.

## Three older mechanisms, used literally here

- [The relation-code support enumerator](https://github.com/eliottcassidy2000/math/commit/e76b2730) isolates support-three relations. Replacing scalar coefficients by signed vertex-incidence columns gives the triangle identity, and testing induced subgraphs gives the no-mixed-crown claim.
- [The exact overlap variance kernels](https://github.com/eliottcassidy2000/math/commit/80a5f765) distinguish the matched tuples from the formal support of a kernel. Here the corresponding finite statistic is the Schur count, whose entire surviving contribution is the vertex-matched triangle count.
- [The separated multiscale witness](https://github.com/eliottcassidy2000/math/commit/90b87e55) motivates locking the coarse occupancies before checking the low offsets. C>3L makes this carry separation deterministic, not an asymptotic independence assumption.

As a finite cross-check, all 151 sum-free subsets of [1,10] were realized by the displayed formula. Exhausting B₃ subsets of [0,13], five moduli and fourteen cutoffs checked the triangle law and the reflected half-cap in 29,330 windows (6,688 ordered Schur witnesses).

The leading half-cap does not by itself force an odd-degree logarithmic loss: even the sharp positive-density matching examples work on any one finite gap scale. A useful next test is to demand the triangle identity simultaneously in nested or overlapping windows on the *same* edges and vertices; independently marked one-output laws do not encode these identifications.
