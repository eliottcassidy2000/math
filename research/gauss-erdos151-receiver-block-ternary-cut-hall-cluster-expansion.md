# Receiver cuts: three modes per physical block, exact capacity and exponential local-lemma improvements

This extends Parmenides's receiver-cut method and the receiver-forest Hall route [degree-eight Rado proof](https://github.com/eliottcassidy2000/math/commit/54e9c4f9b0d454a6127d8c42d88abdeca8966e81). Work on the maximal cliques of a finite simple graph, ignoring singleton components. A donor is a nonprivate maximal clique that needs a selected pair. Its single-share witness for receiver D is a physical pair owned by precisely C,D. Fix one witness per distinct available receiver (or any chosen subset). At a receiver D let W_D be the simple graph of its actual incoming witnesses. Distinct donors give different edges because a single-share witness has exactly two owners.

## Independent blocks, not whole receivers

A cut of W_D is encoded by one parity on every witness edge. Its cycle sums must be zero over F2. Every simple cycle lies in one block (biconnected edge component, bridges as single-edge blocks); hence any selection of actual cuts independently in each block glues to a global cut of W_D, by adjusting a block's vertex-label complement at its articulation vertex. This is exact even with arbitrarily many blocks at a receiver. When selecting a cut, edges in bipartite blocks can all be retained deterministically. These donors need no probability estimate.

For a remaining block suppose a proper coloring with at most four colors is given. Use four named colors, one possibly unused. The three partitions of the four colors into two unordered pairs give three cuts. Any proper colored edge crosses exactly two of these partitions and is uncut in precisely one. Thus each block supplies one independent ternary variable, and each witness that is not already guaranteed by a bipartite block specifies exactly one forbidden variable value.

A donor with p witnesses at distinct receivers fails iff all p corresponding variables take their designated forbidden value. The bad event has probability 3^(-p), not 2^(-p). Different blocks at the same receiver are independent because the chosen block cuts glue. These events are actual independent-variable constraints, not claims of independence between arbitrary overlapping triangles.

## Deterministic fractional Hall version

For arbitrary donor sizes, construct the incidence graph from unguaranteed donors to their named four-colorable witness blocks. If every donor subset S has at least |S| total capacity among its incident blocks, each block having capacity two, assign each donor to one of those blocks by capacitated Hall. At a block avoid the at most two forbidden variable values of the donors assigned to it. Its third ternary mode is legal. Every donor now has a crossing witness. In particular if each unguaranteed donor has at least p witnesses and each nonbipartite block has at most 2p witness edges, simple incidence counting gives the capacity-two Hall test. The exact condition depends on block membership and does not bound receiver size or overlap degree.

## Cluster-expansion version

Suppose every unguaranteed donor has at least p>=2 witnesses in distinct receivers; retain p. Every nonbipartite witness block is four-colorable and contains at most B witness edges. The closed dependency neighborhood of a failing donor event is covered by p cliques, one for each of its block variables, each at most B events. In [Pegden's algorithmic cluster-expansion local lemma](https://arxiv.org/abs/1102.2853), set uniform activity mu>0. The independent-set polynomial of the closed neighborhood is at most (1+B mu)^p: allowing one event from each covering clique overcounts the independent event sets but never undercounts them. It suffices that

    3^(-p) <= mu/(1+B mu)^p.

Optimizing the right side with mu=1/[B(p-1)] gives the exact sufficient threshold

    B p^p <= 3^p (p-1)^(p-1).

For binary fair vertex cuts (without the four-color condition), the same argument uses 2^p instead of 3^p in the numerator.

Exact integer thresholds B for four colors versus fair binary cuts:
    p        3       4       5       8     10     14        20
    four     4       8      19     322   2287 130367  65787532
    fair     1       1       2      12     39    446     19784

The larger numbers are bounds on actual block edge counts, not on degrees. They are computed by integer division; the algorithm resamples only the block modes of failed events and terminates in expected finite time. The simpler symmetric LLL also applies using probability 3^(-p) and dependency degree <=p(B-1), with its usual (weaker) sufficient threshold.

## From these cuts to #151

Choose one crossing witness per donor. All incoming chosen marks at each receiver make a bipartite graph. The functional request graph has one outgoing request at each donor and zero at other cliques, with no indegree cap. Apply the prior binary/forest pruning on each tree and directed cycle: a donor uses its outgoing mark only if not already covered by a chosen incoming tree mark, and cycle requests are similarly suppressed where a tree mark covers the vertex. A clique with no outgoing mark only contains a subset of its incoming cut graph. A tree or cycle vertex using its outgoing mark has at most one other cycle mark and no incoming tree mark. An uncovered clique with a private pair adds just that mark. Thus each original maximal clique's selected edges are triangle-free. Any possible marked triangle belongs to an original maximal clique, so the entire selected graph is a triangle-free spanning selector. Its independent H(n)-set proves Erdős #151 on this class.

Scope: an exact sufficient class, not the unrestricted conjecture. Four-colorability concerns the witness blocks, not the entire original graph or its clique-overlap graph. Bipartite receiver stars, even those of huge degree, are free. A receiver may have an arbitrarily large number of small 4-colorable nonbipartite blocks. The remaining donor dependencies are on named block modes, not receiver orbits. This gives an alternative to Hardy's deterministic one-defect-block loss matching when a block needs several deleted edges.

## Historical connections
- [August endpoint-retaining cohomology audit](https://github.com/eliottcassidy2000/math/commit/047aa3575c2f9574fb41ecb5ec5965579e1ca7b6) separates relative classes from endpoint lines: here articulation vertices carry the removable phase while cycle parity stays inside a block.
- [Two-child quadratic reciprocity squares](https://github.com/eliottcassidy2000/math/commit/9681cd12f6c1c0de60fce512f10e5fb3f00ffc98) retain independent physical child responses and an exact mixed parity. The three color-pair splits similarly preserve the exact crossing count per physical edge, not an average over orbit labels.
- [July graceful edge-sum discriminant factorization](https://github.com/eliottcassidy2000/math/commit/47b525bb9347e92a5ec64be7e5254a0c599e5fe8) uses a vertex sign gauge on bipartite graphs. Here the named bipartite witness cut is the gauge that guarantees incoming selections cannot close a triangle.

The next step is to replace the four-color condition by the exact fractional cut distribution of each block, then optimize nonuniform event activities using only actual donor incidences. That cannot confuse an odd-cycle-free forest with the more permissive triangle-free physical selector.
