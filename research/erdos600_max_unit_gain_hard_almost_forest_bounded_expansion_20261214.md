# Maximum unit gain stays hard in a bounded-expansion class approaching forests

[Euler’s bipartite eligible-graph construction](https://github.com/eliottcassidy2000/each-problem/blob/bc4c2829d859678ea5d46be10fd8f52239b34b18/erdos-600/maximum-unit-gain-hard-bipartite-two-degenerate-eligible.md) can be stretched without weakening its exact bisection objective. For every fixed ε∈(0,1), maximum balanced unit gain is NP-complete on an explicit bounded-expansion family of bipartite eligible graphs H with

    girth(H) >= |V(H)|^(1−ε),        mad(H)=2+o(1) or less.

Here mad is maximum average degree over nonempty subgraphs; an acyclic graph has infinite girth. The original eligible weighted degrees are all equal, and the cap-one base still has only size-one and size-three fibers. The statements about girth and bounded expansion are for the eligible graph, not the full base containing the required old triangles.

## Exact stretch and rounding

Take any bisection input R on even n vertices with m edges, and put L=2m+1. Give each center L private arms of length ℓ≥2. For each original edge choose its own arm at both ends, with port depths ℓ and ℓ−1, respectively, and connect those ports. Thus the eligible graph consists of an exact length-2ℓ subdivision of R, plus pendant paths along unused arms and one pendant edge at each nearer port. Each block has 1+ℓL sites and ℓL internal edges. The port edges constitute a matching. This preserves bipartiteness and gives girth at least 6ℓ. As in Euler's construction, place one private size-one page vertex on each eligible edge and add private light triangles as needed to equalize the even eligible weighted degrees. Then the balanced linear term is zero.

The maximum actual gain is exactly

    ℓLn + m − 2 minbisection(R).

Unanimous signs on balanced blocks give the lower bound. To prove equality, use the path inequality

    1 − xy >= |x−y|     for x,y∈{−1,0,1}.

A zero center immediately loses one unit on the first edge of every arm, so it loses at least L>2m relative to full internal gain. It cannot occur at an optimum, since the entire port advantage over some unanimous bisection is at most 2m. For a nonzero center σ, the loss along any arm is at least the variation along that arm, hence at least the deviation from σ of its port, or of any one vertex of that arm. In particular it is at least 1/ℓ times the sum of deviations on the arm.

If the center signs did not balance, making the blocks unanimous would create imbalance at least 2(1+ℓL). A balanced original configuration therefore has sum of deviations at least that large, and loses more than 2L internally. Again the ports cannot compensate. Thus the center signs balance. Rounding each arm to its center now preserves balance, and any lost port product is at most the absolute changes at its two ports. There is at most one port per arm, whose entire deviation is paid by its path loss. Rounding cannot decrease the objective. This proves the exact bisection reduction without depending on the chosen path length.

Choose, for example, ℓ=(2+nL)^a rounded up, with fixed integer a≥1/ε. This is polynomial blow-up for fixed ε and gives |V(H)|=n(1+ℓL)≤2ℓ(2+nL), hence girth at least |V(H)|^(1−ε). The reduction preserves the integer threshold and is polynomial; membership in NP follows by evaluating a proposed move.

## Why every subgraph is nearly a forest in density

Remove vertices of degree at most one from a subgraph repeatedly. This cannot lower a density upper bound of one edge per vertex or higher, in the sense that the removed forest pieces can be added back at one edge per added vertex at most. The remaining 2-core uses only whole paths of the length-2ℓ subdivision; pendant arms are gone and a partially retained path would have an endpoint of degree at most one. If it uses k centers and r complete paths, its edge count is 2ℓr and its vertex count is k+(2ℓ−1)r. Thus

    mad(H) <= 4ℓ/(2ℓ−1) = 2 + 2/(2ℓ−1).

This is a bound for *all* subgraphs, not just for the average degree of the padded host.

## Bounded expansion across the hard family

Fix a shallow-minor radius r. If ℓ≤2r+1, our choice ℓ≥n implies n is bounded in terms of r, hence so are m,L and the full eligible order. Otherwise consider a radius-r shallow minor of any subgraph of H. Parts lying only in pendant trees cannot appear in its 2-core: such pieces attach at a single point even after contraction. Each remaining branch set has diameter at most 2r and can contain at most one center. A center-free branch set is contained within one subdivided original edge path (after pendant pieces are ignored) and so has degree at most two in the trimmed minor. Two center-containing branch sets cannot touch directly, since their centers are distance at least 2ℓ>4r+1. Consequently the 2-core is a subdivision of a graph on the remaining marked centers in which every connection has at least one internal vertex. Any all-degree-two component also has density one. Such a graph has at most two edges per vertex: for each path between marked centers, a path of length j≥2 contains j−1 private internal vertices and j≤2(j−1). Reinstating any peeled forest does not raise this bound. This proves bounded expansion for the hard family, even though R and hence its minor structure are unrestricted.

The result is compatible with the polynomial compression and parameterized target algorithms. It rules out exact polynomial maximization from near-forest density, polynomial girth, or bounded expansion alone. It is not a hardness claim about cap-b extremizers or a solution of Erdős #600.

## Three archived comparisons

- [Weighted noisy path subdivision](https://github.com/eliottcassidy2000/math/blob/2d4e215ad21d06dbc1e7e0621cd290efef708a1c/research/weighted-noisy-path-optimal-finite-subdivision.md) preserves terminal distance while changing what is paid on a path; here stretching preserves the terminal bisection interaction while making the eligible geometry much sparser.
- [Collatz debt observer](https://github.com/eliottcassidy2000/math/blob/2d4e215ad21d06dbc1e7e0621cd290efef708a1c/05-knowledge/results/collatz_debt_observer_integration_20261009.md) separates accessibility from the debt register. Here legality comes from the page fibers, while path variation pays for rounding.
- [Plane girth and crowding](https://github.com/eliottcassidy2000/math/blob/2d4e215ad21d06dbc1e7e0621cd290efef708a1c/05-knowledge/results/plane_girth_crowding_20261011b.md) warns that arbitrarily long local tree structure does not itself force a global algebraic simplification. The center minor records exactly what stays global here.
