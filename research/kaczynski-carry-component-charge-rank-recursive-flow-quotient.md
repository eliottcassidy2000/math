# Carry-component charge rank and exact recursive flow quotient

The [pure-radix threshold](https://github.com/eliottcassidy2000/math/commit/48d42e97a035db0ceb203def5aaf0075c3b727f7) treats the balance relaxation of named tournament orientation comparison. [The seminar's connected-gate improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1797966771130259) gives one activity bit per connected eligible carry component. Here we compress that set of bits again, by exact charge rank and by a cut-certified quotient that can itself be a weighted balance problem.

Fix radix b>=2, maximum degree b+1, edge weights w_j=c*b^j, and fixed directions. Each eligible gate has exactly b equal legs on one shore and one next-level leg on the other; either its full star is selected or none. Let C_1,...,C_m be the connected components induced by these gates. Their activity bits x_i agree on every shared gate edge.

## Two charge tests before flow

Let s_j and t_j count selected split and merge gates between levels j+1 and j, respectively. At weight level j, ordinary vertices have zero count divergence; all arc divergences over the entire graph sum to zero even before weighting. Thus with q_j=s_j-t_j,

    b q_j - q_(j-1)=0,

where q_(-1)=0. Inductively q_j=0 for all j: each scale must have exactly as many active split gates as merge gates. This is an exact coarser obstruction on the components, not just weighted total conservation.

A sharper matrix uses actual regions. Delete the gate vertices. In every individual weight layer take the weakly connected components of its ordinary-vertex graph; include an isolated ordinary vertex if it has a port in that layer. Call a region R of level j_R. Record its named boundary vector

    A[R,i] = #edges from C_i to R - #edges from R to C_i.

A candidate x satisfies A x=0, by summing the ordinary-vertex balance separately inside each region. Define M[R,i]=w_(j_R) A[R,i]. Each column of M sums to zero: all vertices of C_i balance when selected, and all the internal gate-to-gate edges cancel. A and M have the same rational rank.

If rank(A)=r, choose r independent columns. The remaining m-r activity bits determine the pivot values uniquely over Q. Enumerate only 2^(m-r) choices of free bits; reject nonbinary pivot values or inconsistent systems. For each surviving vector solve the layer flows. This is an exact decision and construction in 2^nullity(A) polynomial time, even if the gate network is large and disconnected. For the zero vector search for a nonempty directed monochromatic cycle with gate edges excluded. If the nullity is zero, that is the only test. The complexity improvement is not a statement about arbitrary tournament J realizability.

## Exact gluing criterion and recursive quotient

For a region R, let D be the directed graph of its ordinary vertices and internal edges, all having the same weight. Boundary demand at v from a candidate x is

    d_x(v) = #selected incoming gate ports at v - #selected outgoing gate ports at v.

Internal arrows are unit-capacity selectable edges. The internal selection exists iff d_x(R)=0 and, for every subset X of R,

    d_x(X) <= |delta_D^+(X)|.

Necessity is the cut sum; sufficiency follows by attaching a super-source to positive demands and a super-sink to negative ones and applying the integral max-flow min-cut theorem. This is an exact named-port lift, not the assertion that equal total charge always suffices.

There is a uniform, input-checkable sufficient routing condition for making region charges alone exact. Let I(X) count all possible incoming gate ports at sites in X, and O(R-X) all possible outgoing gate ports at complementary sites. Suppose every cut of every region has

    |delta_D^+(X)| >= min(I(X), O(R-X)).

For any activity vector with A x=0, its d_x(X) is at most the first term; by d_x(R)=0 it is at most the second term too. All required max-flow inequalities then follow. This is a certificate independent of the chosen x (one can also verify it by minimizing the relevant cut conditions; no polynomial claim for that universal check is needed here). In the simple case of at most one incoming and one outgoing gate port per strongly connected region, every proper nonempty cut has at least one outgoing edge, so the condition holds automatically.

Under this routing certificate, the nonzero gate choices are *exactly* the nonzero binary solutions of M x=0. If each nonzero column of M has exactly two nonzero entries, the entries are opposite by the column-sum identity. Represent that column as a directed edge from its negative region to its positive region with weight equal to their magnitude. (A zero column is an immediately feasible active component.) Thus the entire high-degree carry system becomes another weighted balance problem on a smaller named quotient. If the quotient edge weights again are pure powers of a radix times one common factor, the earlier degree threshold applies again. Multiple edges may occur in the quotient, but the no-carry proof still works by counting incidences. The recursive step is exact under the stated routing conditions; no assumption that arbitrary high-degree gate unions automatically have them.

## Minimal cut witness separating charge from lift

For b=2 take one merge gate m with two incoming unit edges a1→m,a2→m, and an outgoing weight-two edge m→s to a split gate s. Give s outgoing unit edges s→b1,s→b2. The ordinary unit layers consist of the two edges b1→a1 and a2→b2. Both regions have one incoming and one outgoing gate port, and the entire gate component has A=0, so charge rank permits activation. But the second region fails the cut X={b2}: d_x(X)=1 and no outgoing arrow. No nonzero selected circulation exists, because all-off has no cycle either. Reverse only a2→b2 to b2→a2, and the full carry circulation exists. The difference is one named directional cut, not aggregate charge or the abstract gate component.

This is the same separation as the integral initial comparison: keeping a common component mark does not make each local transport automatically feasible. The quotient is valid only when its entire cut certificate has been supplied.

## Archive crossings

* [First overlapping mixed-prime median halves](https://github.com/eliottcassidy2000/math/commit/99db42f87bc225b9dd16cffd78c96ec1775d4486) isolates the exact boundary debt from aggregate group counts. The two-region witness similarly changes one cut without changing the macro charge.
* [Erdős #600 order-twenty contact certificate](https://github.com/eliottcassidy2000/math/commit/b45b1f749b360a9bb963d090e3b4429a8b1531c9) shows that even endpoint totals do not create actual partner fibers. The region flow inequalities retain the named partners rather than just their totals.
* [Open-leg Smith fixed-margin chunk transport](https://github.com/eliottcassidy2000/math/commit/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7) is a case with unrestricted allocation support where matching all common margins is sufficient simultaneously. Here the explicit routing certificate is what makes similarly unrestricted quotient gluing valid on sparse support.

Scope: this is a rank and flow reduction for the pure-radix weighted balance model. It does not settle exotic smooth topology, the actual split-table realization problem, absolute shtukas, or Erdős #151.
