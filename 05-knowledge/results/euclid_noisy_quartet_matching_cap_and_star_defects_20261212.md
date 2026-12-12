# Noisy quartet cuts: matching capacity and exact star-defect bands

Setup: let (S) be a set of (a) edges of (K_n), regarded as a shore of the comparison graph (L(K_n)). Put (R=n-2) and let (T) be the full comparison boundary size. This note adds a per-shore certificate to [Euler's degree-square audit](https://github.com/eliottcassidy2000/math/commit/a37cddae567c1d4fb52d44c56f93f569ce6df614) and the subsequent full-cycles-first refinement. It does not claim a new uniform threshold.

## A second invariant of the same cut

Let (B_S) be the bipartite graph of comparison edges across (S), and let (
u) be its maximum matching size. The crossing edges of any Hamilton cycle have degree at most two, and are bipartite, hence split into two matchings by alternating on paths and even circuits. Thus a Hamilton cycle uses at most (2
u) crossing edges. Equivalently, any (c)-vertex cover of (B_S) certifies a ceiling (2c); by König's theorem the sharpest certificate of this form has (c=
u). This need not be attainable by a Hamilton cycle.

In a Hamilton decomposition with (R) cycles, if (b) cycles hit a cut at least four times, (Tle 2R+(2
u-2)b). For (
u>1), one may therefore replace the usual denominator (2a-2) in the full-cycles-first audit with (2
u-2), without changing the conditional cover argument. The degree-square invariant determines (T); it does not determine this packing ceiling.

**Clique case.** If (S=\binom X2), (|X|=x), the only nonisolated exterior vertices are the (x(n-x)) edges of the underlying complete bipartite graph from (X) to its complement. The cross comparison graph is biregular (degrees (2(n-x)) and (x-1)), so edge-counting the neighborhood of a subset of the smaller part verifies Hall's condition. In particular (
u=min{\binom x2,x(n-x)}) and (T=x(x-1)(n-x)). For (x/n	o1/sqrt{2}), the generic denominator certifies ((1-1/sqrt{2}+o(1))n) hitting cycles whereas the matching certificate gives ((1/(2sqrt{2})+o(1))n). Complementing the shore changes neither invariant.

**Stability.** If (S) differs from a clique shore in at most (r) comparison vertices, a cycle's cut size changes by at most (2r). Thus (2[x(n-x)+r]) is a cheap certified ceiling even without computing a matching. Likewise the full boundary changes by at most (2(n-2)r). Together, any (o(n^2))-tube about these near-half clique shores (or their complements) inherits the stronger asymptotic number of hitting cycles. This alone does not control the count of all other near-half shores. A concrete next task is an exact finite audit with a near-extremizer split.

## Exact sparse profile away from stars

Write (D(S)) for the number of unordered disjoint pairs of edges in the underlying (a)-edge graph. Subtracting the internal edge pairs in the line graph gives (T=a(2n-3-a)+2D(S)). For any vertex (v) of degree (h), let (F=S\setminus E(v)) be the edges not incident with (v), and (k=|F|=a-h). Count disjoint pairs of one hub edge and one edge in (F), then add the pairs entirely in (F):
[
D(S)=k(h-2)+sum_{f\in F}|f\setminus N(v)|+D(F).
]
In particular, for (kge1, age4k+3, nge a-k+1), among shores with maximum degree at most (a-k) the minimum boundary is
[
a(2n-3-a)+2k(a-k-2).
]
To see this set (h=Delta(S)). When (hle k+2), there are at most (a(h-1)) adjacent pairs, so (D(S)ge a(a-2k-3)/2ge ak>k(a-k-2)). On (k+2<hle a-k), the concave parabola ((a-h)(h-2)) is strictly above (k(a-k-2)) except at (a-k) (the other equal endpoint is (k+2)). At (h=a-k) equality means all the peripheral edges lie among the hub's neighbors and are pairwise intersecting. Such a family is a star, or a triangle if (k=3): two intersecting edges force any edge missing their common label to close their triangle, and no fourth edge is then possible. The hypothesis leaves room for the required neighbors and makes the hub unique.

For (h=a-k) the labeled extremal count is (n\binom{n-1}{h}) times (\binom h2) if (k=1), or (h\binom{h-1}k+mathbf1_{k=3}\binom h3) if (kge2). For example, over all (2^{21}) labeled shores of (K_7), the seven-edge nonstars at the second cut level have exactly (105) examples, with (D=4) (boundary (50)); the theorem predicts both. For one peripheral edge and any feasible (h), the three corrections above (D=h-2) are (0,1,2) according to how many of its endpoints lie outside the hub's neighbor set. If there are (u=n-1-h) such labels, the three multiplicities per choice of hub and neighbor set are (\binom h2,hu,\binom u2).

Related extremal context: [Ahlswede–Katona](https://real.mtak.hu/21103/1/paper_37.pdf) (unconstrained degree squares) and [Das–Gan–Sudakov](https://arxiv.org/abs/1305.6715) (minimum disjoint-pair counts of set systems). The sparse degree-constrained calculation above and the near-half matching ceiling address different parts of the audit.
