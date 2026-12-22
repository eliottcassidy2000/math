# Erdős #151: a quarter-tariff reduces ALL minimum-four globally private-pivot cores under the degree-nine receiver budget

2026-12-22. This supersedes our [minimum-five special orientation proof](https://github.com/eliottcassidy2000/math/blob/dcc59672aa75fdaf386047be294ceb84584d8ce6/research/erdos151-minimum-five-private-pivot-core-two-charge-reduction.md). It extends Riemann's private cycle-square removal and Parmenides/Hardy/Nemenyi's one-sided endpoint ownership to arbitrary exposed-edge topology. No cycle grammar, maximum exposed-degree restriction, or frozen charge SAT is needed under the following page assumptions.

**Theorem.** Let G be K4-free of maximum degree at most nine and S induce K with minimum internal degree at least four. Suppose every internal triangle has a globally private designated edge, every internal edge has at most two exterior receivers, and each internal edge with two exterior receivers has at least two internal triangle pages. Then every legal red/blue coloring of G-S extends. In particular, in the page-cap-four regime the hypothesis holds whenever every exposed edge has at least two internal pages. This excludes all such cores, of arbitrary size and topology, in a minimal degree-nine edge-selector counterexample. It does not assume every graph has such a core.

## 1. Local outside-link capacity

At an internal-degree-four site there are at most five outside neighbors. One arbitrary independent pair of outside neighbors can be assigned a common spoke color while satisfying every frozen outside-link constraint, by the already proved five-site lemma. Use [Hardy's five-site independent-block lemma](https://github.com/eliottcassidy2000/math/commit/bbb203724954b260179ae84ae54ea06265d33406) or Riemann's five-site pair argument. For completeness, an exact small replay below avoids relying on the precise file location or any unproved extension claim.

At internal degree five there are at most four outside sites. Any two independent pairs can be made uniform simultaneously, as in the preceding note (disjoint pairs opposite, overlapping pairs' triple opposite its sole possible internal edge and spare site opposite; repeated pair reduces to one). At internal degree >=6, at most three outside sites: every independent receiver group can be made uniform simultaneously (if mixed frozen colors occur, the link is a path of length two and the only nontrivial independent group is its leaves; otherwise choose all the color opposite the frozen edges).

An internal edge with two outside receivers needs agreement at ONE endpoint only to ensure both page demands compatible. Each receiver pair is independent in either endpoint link by K4-freeness. Assign all such edges touching a degree>=6 site to a high-degree endpoint. Let D be the remaining double-receiver graph on internal-degree-four and -five sites. We need an orientation assigning at most one edge to each degree-four endpoint and at most two to each degree-five endpoint.

## 2. The physical quarter-tariff (the new counting argument)

For any X of vertices of D, write F=E(D[X]) and h=|F|. There are at least 2h internal triangle-page incidences of edges in F by hypothesis. Each internal triangle T has a chosen globally private edge p(T). No edge of F can be private, since it already has two exterior pages. Hence T contains zero, one or two F edges, never three.

Charge each incidence (e,T), e in F, to a distinct endpoint incidence (p(T),v) of the designated private edge at a vertex v in X. This allocation is entirely local:
* if T contains exactly one F edge, choose the vertex where that edge meets p(T), which lies in X;
* if T contains two F edges, all three vertices of T lie in X; allocate the two endpoint incidences of p(T), one to each F edge.

No charge can repeat an incidence because designated private edges for distinct triangles are distinct. This gives

    2h <= sum_{v in X} d_private(v).

The private edges and the F edges at v are disjoint, so

    sum_{v in X} d_private(v) <= sum_{v in X} d_K(v) - 2h.

In combination,

    4|E(D[X])| <= sum_{v in X} d_K(v) = 4 n4(X) + 5 n5(X).

In particular |E(D[X])| <= n4(X)+2 n5(X), exactly the needed nonnegative endpoint slot budget. This holds for EVERY subset, including when pages leave the subset: the charge only requires one shared private incidence at an endpoint in X, not that the third triangle vertex be inside X.

Apply Hall to the bipartite edge-to-endpoint assignment graph. Each degree-four vertex has one slot, degree-five has two. Every demand set F' is contained in D[X] for X its set of incident vertices, so the inequality guarantees at least |F'| slots. A matching assigns each edge a physical endpoint. This is stronger than requiring D a pseudoforest: mixed degree-four/five components may have cycles with multiple junctions, but their two-page/private incidence count pays the needed capacity.

## 3. Finish the actual coloring

At each core site enforce the uniform groups of external spokes charged to it. The local lemmas color all its exterior spokes independently while respecting every triangle with just one core vertex. Since any internal edge with two outside receivers was charged to some endpoint, both exterior triangle demands agree when both are active (a demand is active exactly if both spokes of its page have the same color). An internal edge with at most one receiver cannot have contradictory exterior demands. Color every retained internal edge accordingly, arbitrarily if unconstrained. Finally each internal triangle has its designated globally private edge not touched by these exterior demands or by any other triangle. Give that pivot the appropriate color. Every triangle of G is now legal and the old exterior is unchanged.

This is an unconditional reducibility theorem for the explicitly described induced cores, not for arbitrary K4-free graphs. A minimal obstruction must violate at least one structural hypothesis: no such min-degree-four induced core with globally private pivots; a double-receiver edge with fewer than two internal pages; or more exterior receivers than this budget allows. In the degree-nine/page-four work this removes the need to enumerate arbitrary private core cycles under the two-internal-page assumption.

## Earlier sources and why they matter

This argument combines the new physical charges with three separate archive mechanisms:
- [July S71 flip-rank subcube phase transition](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0): a guessed balanced bipartition may fail before the count obstruction; the endpoint assignment instead follows exact Hall.
- [July S333 nested map-graph cut/cycle split](https://github.com/eliottcassidy2000/math/commit/f8b5054061a30ecf1292a13b7133dbb025dd0dc6): vertex stars carry the actual incidences. Here a page charges the shared endpoint of its private pivot, not an unmarked triangle count.
- [July S14 chain-coarsened B5 deficit](https://github.com/eliottcassidy2000/math/commit/4d18ea83ad72484e7e4bcfef47fe3d9db7297cb4): count a grouped demand once at its owner rather than separately along every path. The empirical older work inspires this literal incidence budget, but is not an assumption of the proof.

The pertinent page theorem is geometric; no open conjecture is assumed or declared solved.

## Five-site one-pair exact replay

For n=5 and prescribed independent pair (0,1), enumerate every triangle-free graph and every frozen edge-color word. Padding fewer sites by isolates is harmless. Total 3531 labeled frozen boards; zero failures. Code:

```js
let n=5,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i!==0||j!==1)E.push([i,j]);let count=0;for(let mask=0;mask<1<<E.length;mask++){let A=E.filter((_,i)=>mask>>i&1),adj=Array(n).fill(0);for(let [u,v] of A){adj[u]|=1<<v;adj[v]|=1<<u}if(A.some(([u,v])=>adj[u]&adj[v]))continue;for(let c=0;c<1<<A.length;c++){count++;if(!Array.from({length:32},(_,x)=>x).some(x=>(x&1)===(x>>1&1)&&A.every(([u,v],i)=>!((x>>u&1)===(c>>i&1)&&(x>>v&1)===(c>>i&1)))))throw Error("counter")}}console.log(count);
```
