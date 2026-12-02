# Recognizing a Moore graph from the exterior contacts of triples

**PROVED equivalence.** Given two tournaments on the same 3,250 labelled sites, multiply their skew edge signs to obtain symmetric signs $S_{ij}$ on distinct pairs. Fix three sites $i,j,k$. For each outside site $v$, record $(S_{iv},S_{jv},S_{kv})$ up to simultaneously negating its three signs. There are four possible classes. Count the sites in each class and sort the four counts. These observers encode a degree-57 Moore graph if and only if every triple has one of these two profiles:

| Sorted exterior counts | Induced graph on the three sites in the recovered graph |
|---|---|
| $(56,56,56,3079)$ | Independent |
| $(55,56,56,3080)$ | One edge or a two-edge path |

On valid data the **one bit identifying the first row** suffices to recover the entire labelled graph. The four counts use no arcs internal to the specified triple. Switching either tournament at an arbitrary vertex subset permutes the four classes uniformly for this triple, preserving their sorted sizes. Existence of the degree-57 graph remains open.

## Why the exterior profiles suffice

Use first the Seidel representative of an actual diameter-two Moore graph, taking an edge as a minus sign. Any pair $i,j$ of vertices has exactly $2d-2$ distinguishing sites outside the pair, where $d$ is the graph degree. Adjacent sites have no common neighbor and each sees $d-1$ further sites. Nonadjacent sites have one common neighbor. At $d=57$ this gives 112 in both cases.

Of the four projective contact classes on a triple, one has all coordinates equal. Each of the other three singles out one site whose sign differs from the other two. Write $c_i,c_j,c_k$ for the three counts. Then
$$
      c_i+c_j=112-[A_{ik}\ne A_{jk}]
$$
and similarly around the triple. On an independent triple these sums are all 112. If one edge or two edges occur, precisely two sums are 111. Solving the three equations gives the counts in the table. Triangle-freeness exhausts the possibilities. These calculations apply in every switching representative because its change on each exterior column is a common column sign times three fixed row signs.

Conversely start with arbitrary symmetric relative signs satisfying the table. Fix $i,j$. The two possible values of $S_{iv}S_{jv}$ partition the four classes on a triple $(i,j,k)$ into two pairs. The smaller of the two resulting counts over $v\notin\{i,j,k\}$ is always 111 or 112. Now let $t$ be the minority count over *all* $v\notin\{i,j\}$. Both polarities occur, and the counts are far from a tie. Removing a site of the majority type gives $t$; removing one of the minority type gives $t-1$. Therefore $t=112$. With diagonal zero for $S$,
$$
                |(S^2)_{ij}|=3248-2\cdot112=3024
$$
for every pair. The [two-graph equivalence and switching inverse](../moore_even_odd_pentagon_20261202/TWO-GRAPH.md) then give the Moore graph. No presumed consistency of a preferred representative on overlapping triples is required.

Once the data are valid, the independent-triple flags alone give a second inverse. Every edge belongs to zero independent triples. For a nonedge the two neighborhoods have union of size $2d-1$, so exactly $n-2-(2d-1)=d(d-2)=3135$ choices complete it to an independent triple. Thus thresholding the number of flags incident to a pair at 1,568 recovers all edges even if **up to 1,567 triple flags at each pair are wrong**. This robustness statement assumes a valid graph before the flag errors.

## A common homogeneous triple and the entropy distinction

For both observers to have the three sites as a homogeneous block, each exterior site must see the whole triple in the same direction in each observer. Their relative contact column then has all coordinates equal. Allow independent vertex switchings of the two observers. On the three sites this only chooses which of the four classes should become constant. Therefore at least 168 exterior sites differ from that class on an independent triple, and at least 167 on an edge-containing triple. These are exact minimum edit counts for making the *relative* columns uniform up to sign. A nonconstant three-bit column can reach the desired projective class by changing a single contact. They are lower bounds for making two specified observers simultaneously homogeneous.

The [conditioned triple entropy](../tournament_entropy_triple_decoder_20261202/README.md) of one tournament distinguishes directed triangles from transitive triples. Even knowing every such bit for *each* observer loses the relative contact information. To see this for any putative Moore instance, choose one observer transitive, with two sites $u,v$ consecutive in its total order. Choose the second observer by multiplying its signs by the desired Moore relative matrix. Now swap just those two consecutive sites in the transitive order while keeping the second observer fixed. All conditioned triple bits in both observers stay the same. The relative matrix changes its entry on $uv$ and its symmetric mate. Every pair involving exactly one of $u,v$ now has absolute Gram entry $3024-2$ or $3024+2$, because precisely one term of its off-diagonal Gram sum changed sign. The other pairs keep their old entries. Thus exactly 6,496 pairs fail the Moore condition.

## The real ranks across vertex cuts

There is also an obstruction on blocks of any size. For a cut $M,\bar M$, each exterior site supplies the whole vector of relative signs on $M$. In a Moore solution every cut with $1\le m=|M|\le57$ has real row rank *exactly* $m$, unchanged by switching. For a given $i\in M$, at least $57-m+1$ of its exterior neighbors are adjacent to no other vertex of $M$. Indeed, among its $57-d_M(i)$ exterior neighbors, a shared neighbor consumes a distinct nonneighbor of $i$ in $M$, and there are only $m-1-d_M(i)$ such sites. In the Moore representative a linear dependence with coefficients $x_i$ therefore gives $2x_i=\sum_{j\in M}x_j$ for each $i$, by applying it to such a private neighbor. The sum forces zero when $m\ne2$. For $m=2$ an exterior site neighboring neither vertex also forces the sum to vanish.

For larger cuts put $n=3250$, $\ell=n-m$ and $c=115/3250$. The real symmetric matrix $2A+I-cJ$ vanishes on constants and has operator norm 15, by the Moore eigenvalues $7,-8$ off constants. If $e$ is the number of crossing edges, its off-diagonal cut block has squared Frobenius norm $4(1-c)e+c^2m\ell$. Also $e\ge50m\ell/n$: test $57I-A$ on the centered indicator of one side using its smallest positive eigenvalue $57-7$. Consequently
$$
  \operatorname{rank}_{\mathbb R} S_{M,\bar M}
      \ \ge\ 
  \left\lceil\frac{m\ell}{225}\left(\frac{200(1-c)}{n}+c^2\right)\right\rceil-1 .
$$
Indeed the rank of the cut block of $2A+I-cJ$ is at least its squared Frobenius norm divided by $15^2$, and its negative differs from $S_{M,\bar M}$ by a rank-one matrix. For $58\le m\le1625$ this gives rank above one, so no cut with both sides of size at least two can be a common homogeneous block of the two observers in any switching gauge. This strengthens the [ordinary support-module obstruction](../moore3250_pentagon_score_fibers_20261201/README.md) to the whole switching class.

At the balanced cut the bound is 711. The rank of an entrywise product of real matrices is at most the product of their ranks, by expanding each into rank-one terms. Thus at every balanced cut at least one observer has real sign-matrix rank at least 27. This bound uses real sign ranks; the binary adjacency ranks of individual entropy probes are different quantities.

**FINITE-EXACT controls.** Run `python3 -B branch_check.py` in this directory. The [replay](branch_check.py) checks all 19,600 Hoffman–Singleton triples, both before and after a nonconstant switching. Exactly 12,250 have profile $(6,6,6,29)$ and 7,350 have $(5,6,6,30)$; the flags recover every edge. The consecutive transposition spoils 96 Gram pairs while keeping the individual cyclic-triple data. In Petersen *all* 120 triples have the same sorted profile $(1,2,2,2)$, so this particular unlabelled contact statistic loses its decoding power at degree three.
