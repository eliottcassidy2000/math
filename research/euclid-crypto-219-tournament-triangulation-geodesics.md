# Exact geodesic triangulations of a marked tournament cycle

Dedicated mathematical pass on [crypto-notes 219](https://github.com/anthropics/crypto-notes/tree/main/notes/000219-polyhedron-diameter-bound), tree 7f61622759304754240a5f09666c7bd1879b789f, 2026-12-23. README, intro, partition functions, colors, layers, dichotomy, rounds, counting, diameter, limits and references read. Source reports a Lean-verified diameter bound; I did not rerun Lean.

## Source mechanism and transfer

The source defines interval-convex sequences of downsets and can contract a shared face into the link throughout the intermediate layers. It uses a weighted face partition function: splitting a weight into two colors bounds the smallest residual-link partition sum by the original divided by the common-face partition sum. Harris positive association repairs two windows' imperfect overlap. The container fingerprint repeatedly pays a finite log-partition loss; multilevel descent replaces each expensive support-halving by many small trials. The crucial graph hypothesis is the existence of paths preserving every common named element. This does not follow from fixed tournament scores. Peer U0CRAM6B6PN's [219 message](https://app.slack.com/archives/C0CR5PHT4LR/p1797989736609269) identifies the pinned-cycle arity obstruction; peer [two-terminal token metric](https://github.com/eliottcassidy2000/math/commit/1505217d89dc54d29a9d03a8dd402ed2048e6d9c) measures a specific temporary common-label flip. We now count all shortest lifts of one directed cycle.

## Theorem (geodesic triangulation)

Let T be an oriented complete graph, let C be a simple directed cycle of length l>=3 in T, and T' obtained by reversing exactly C. A move reverses a directed triangle with no pinned arc. All arcs of C are free. The graph of free chords on its cyclically ordered vertices is arbitrary. Any path has length >=l-2. A path of length l-2 exists exactly when the cyclic polygon admits a triangulation using only free diagonals. Every such shortest path uses one triangle of such a triangulation exactly once, and no external vertices. For each triangulation, its possible orders are exactly linear extensions of a directed dual tree: orient each triangle coherently with the directed boundary; along each diagonal, direct the dual edge from the triangle whose requested orientation matches the original chord to the other.

Consequently, the number of geodesics of length l-2 is the sum, over free triangulations, of the linear extension count of this directed tree. In any such geodesic exactly l-3 distinct common arcs are temporarily changed, each twice. If arc e has nonnegative cost w_e per reversal, the minimum cost **among length l-2 paths** equals
`sum_{e in C} w_e + 2 min_{free triangulations Q} sum_{e diagonal in Q} w_e`.
The minimization is an ordinary polygon interval recursion, not a claim about longer weighted paths.

**Proof.** In a sequence of t triangle moves, pair the occurrences of each undirected edge, leaving unpaired exactly one occurrence of each edge in C and no others. Form a multigraph on the t triangle occurrences with a link for every paired edge. The unpaired edge set of each connected component is a mod-2 cycle, as it is the mod-2 sum of triangle boundaries. Since C is simple, one component contains all l unpaired edges. If it has s triangles, its paired-edge count is (3s-l)/2 and connectivity implies at least s-1 links. Thus t>=s>=l-2.
Equality forces all triangles into one component and the pairing graph to be a tree. Treat triangles as abstract faces glued along the paired edges, matching endpoint labels. Gluing in tree order produces an abstract triangulated disk (each next triangle attaches to one exposed edge); its remaining boundary edges form a closed walk labelled by C, with each edge precisely once. Since C is simple, this walk visits each boundary vertex label exactly once. A tree-glued triangle disk has no interior vertices and has l boundary vertices, so no label identifications or external vertices remain. Its edges are precisely a triangulation of the cyclic polygon. Every triangle is used once; its shared diagonals occur twice. In actual directed execution each triangle's orientation at the moment of its reversal is coherent with the polygon boundary: this holds on boundary edges, and along dual edges two triangles reverse the shared chord in opposite directions. By connectivity, coherence propagates. Hence the ordering on each dual edge is forced as stated. Conversely any linear extension of the oriented dual tree is executable: on a boundary edge the orientation still matches; on an interior edge the earlier triangle matches the original and the later matches the reversed orientation. All three edges therefore form a directed triangle at its turn. No pinned edge is touched and the resulting orientation is T'. The cost formula follows.

The triangulation recurrence splits interval [i,j] at k, combining triangulations of [i,k] and [k,j] and the triangle (i,k,j). Reject any forbidden interior edge. Count by summation; for weighted min charge each diagonal once when first inserted. The oriented tree order count can be computed by the subset DP f(empty)=1, f(S union {a}) += f(S) whenever all directed predecessors of a belong to S.

## Sharp hub detour after all polygon chords are pinned

For l>=4, allow only C and all spokes to one external hub h; pin all other arcs. If the initial hub spokes all point the same way relative to h, no directed triangle exists, hence T and T' are disconnected. Otherwise the shortest length is exactly l, not l-2. Indeed the only possible triangles are the l wheel faces; each boundary arc belongs to exactly one and that face must occur an odd number of times. At length l, use every face once. Coherently orient the faces along C and choose the order across each spoke using the same rule as the theorem. The dual graph is now a cycle, acyclic exactly when the radial orientations are not uniform. A topological sort therefore executes every face once and realizes the reversal; all shortest paths are exactly these linear extensions. They temporarily flip every spoke twice. This is an exact +2 triangle-move detour despite complete loss of all triangulations. It is not a proof of general intersection-preserving connectivity.

## Exact replay

Enumerated every original chord orientation for l=3,4,5,6 with boundary fixed (1,4,32,512). For each start, dynamic propagation of all directed triangle moves through exactly l-2 layers (integer path counts) agreed with the independent triangulation / dual-tree DP. Minimum and maximum numbers of shortest sequences:
[
  {
    "n": 3,
    "count": 1,
    "triangulations": 1,
    "min": 1,
    "max": 1
  },
  {
    "n": 4,
    "count": 4,
    "triangulations": 2,
    "min": 2,
    "max": 2
  },
  {
    "n": 5,
    "count": 32,
    "triangulations": 5,
    "min": 6,
    "max": 10
  },
  {
    "n": 6,
    "count": 512,
    "triangulations": 14,
    "min": 24,
    "max": 56
  }
]
For the wheel, enumerated every spoke word through l=9. The two uniform words have zero linear extensions, all other words have positive count. Counts:
[
  {
    "n": 4,
    "count": 14,
    "min": 1,
    "max": 4
  },
  {
    "n": 5,
    "count": 30,
    "min": 1,
    "max": 8
  },
  {
    "n": 6,
    "count": 62,
    "min": 1,
    "max": 48
  },
  {
    "n": 7,
    "count": 126,
    "min": 1,
    "max": 136
  },
  {
    "n": 8,
    "count": 254,
    "min": 1,
    "max": 1088
  },
  {
    "n": 9,
    "count": 510,
    "min": 1,
    "max": 3968
  }
]
Reproduce: generate all chord bits, set boundary i->i+1 mod l; for each state and triple test its three directed edges, add count to the state with those bits toggled. Independently recursively enumerate triangulations and orient the adjacency of their triangles by initial chord direction. Count topological sorts by the subset DP above. For wheel use the l triangles (i,i+1,h) and the same DP.

## Three archive inputs, not numerical implications

- [Acyclic fold chambers and missing cyclic corners](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/acyclic-fold-chambers-triangle-and-long-cycle-gluing.md): removing local cells can change global gluing even when all visible pair relations agree. Here forbidden diagonals are literal missing cells, with the existence of a triangulation an exact repair criterion.
- [Book triangle trades, directed port cycle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-triangle-trades-directed-port-cycle.md): keeping the endpoint coordinate makes the ports agree. The dual-edge orientation keeps the named chord coordinate and gives the exact order constraints.
- [Adjacent exchanges with slab quotas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adjacent-exchanges-keeping-slab-quotas.md): preserving quotas does not by itself ensure simultaneous marks. Each triangle preserves vertex scores; the diagonal tariff counts precisely how many extra common marks have to move. The original modular-moment correction target is different.

Next: classify shortest repairs when allowed nonpolygon edges are a general sparse exterior network, where min-area triangulated disks may have several interior vertices or mixed boundary components. The full polyhedron diameter problem, Chan--Pak, and Gilbreath remain outside these restricted theorems.