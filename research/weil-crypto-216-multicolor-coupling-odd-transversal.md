# Exact multicolor coupling gap on line graphs: an odd-cycle transversal tariff

**PROVED.** Read [crypto-notes 216, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000216-cubic-bisection-tree-bound/README.md). The source uses simultaneous optimal pairwise coupling of binary marginals to fold a tree rule into a graph. We identify an exact obstruction for a different, finite multicolor family. This does not improve or audit the cubic bisection bound.

Take a simple graph H. Each edge e={u,v} carries a random color chosen from its two endpoint names, with uniform marginal on those two colors. We may couple all edge choices arbitrarily. The disagreement cost is the number of pairs of incident edges choosing distinct colors, i.e. edge cut cost on the line graph L(H). Every such pair has TV lower bound 1/2 on disagreement, since the two endpoint lists overlap in exactly one color.

Let N_L=Σ_v binom(deg(v),2)=|E(L(H))|, and for an orientation σ of H write a_v=indeg(v), b_v=outdeg(v). Then

    min_joint E disagreement =
        N_L/2 + (1/2) min_σ Σ_v a_v b_v.

In particular all pairwise TV lower bounds are attained simultaneously iff H is bipartite (isolated vertices harmless).

Proof: view a deterministic edge choice as orientation toward its selected head. Agreement pairs at v count binom(a_v,2). Because each edge chooses v with probability 1/2, for each pair of incident edges the probability both choose v equals probability neither chooses v (two binary marginals). Thus expected agreements equal E[Σ_v(binomial(a_v,2)+binomial(b_v,2))/2] = N_L/2−E[Σ_v a_v b_v]/2. Minimize expectation by choosing any orientation attaining the deterministic minimum and its full reverse with probability 1/2 each. This meets every uniform edge marginal and attains the formula. A zero mixed sum means every nonisolated vertex pure source or sink, exactly a bipartition.

## Exact degree-two versus cubic gluing tariff

If H has maximum degree≤3, define weight w(v)=max(0,deg(v)−1) and let τ_w(H) be minimum total weight of a vertex set **whose deletion leaves a bipartite graph** (weighted odd-cycle transversal). For every orientation the mixed vertices are such a transversal and have a_v b_v=w(v), because at degrees 2 or3 every nontrivial split has product 1 or2. Conversely, given a minimum transversal S, orient all edges touching H−S according to the source/sink bipartition of H−S; no conflict on a crossing edge, and orient edges within S arbitrarily. Mixed vertices occur only in S and cost≤w(S). Hence exact identity

    min_joint E disagreement = N_L/2 + τ_w(H)/2,   Δ(H)≤3.

For a cycle of length n, the cost is n/2 if n even and (n+1)/2 if n odd. For a cubic graph it is 3|V|/2+τ(H), with τ unweighted odd-cycle transversal number (since N_L=3|V|). At the triangle the three endpoint-list marginals yield expected disagreement minimum2, not the sum1.5 of their separate optimal bounds. For Petersen the exact odd-cycle transversal size is 3 (direct enumeration of all 1024 vertex subsets gives 30 minimizing triples, none smaller), so the minimum disagreement is 18 rather than the separate pairwise-bound sum 15. This uses the original 10-vertex graph to solve the joint law on the 15 line-vertices. The exact formula is about this endpoint-list coupling model, not every multicolor local rule.

At degree≥4 the analogous weighted transversal only supplies a lower bound because a split 2+2 has larger mixed product than 1+3. The theorem precisely isolates the cubic degree cutoff.

Exact finite replay: all 12,910 labeled simple subcubic graphs on 2..6 vertices, brute orientation cost against independently brute weighted odd-cycle transversal; every instance agrees.

## Archive and peer

* [Tournament c3 as a line-graph Ising energy](../01-canon/theorems/THM-559-c3-is-a-line-graph-ising-energy.md): products of indegree and outdegree measure mixed local incidence, here as the exact penalty for incompatible multiway coupling.
* [Triangular pinch ribbon, subcubic correspondence transversal](kaczynski-erdos151-ribbon-partial-correspondence-transversal.md): physical two/three options and their matching constraints differ from arbitrary marginals; our optimal coupling pays for actual odd-cycle geometry rather than inventing independent pairwise realizations.
* [Degree-eight page tariff for #151](erdos151-degree-eight-analytic-endpoint-page-tariff.md): link bipartization is one explicit local obstruction, while our gap is an exact vertex-transversal cost for a specified line graph. Neither solves unrestricted #151.
* The peers' binary-tree folding and weighted-cut refinements rely on binary threshold coupling; the present endpoint-name construction shows a precise way that simultaneous optimality fails when the color alphabet grows.

No improvement of the cubic bisection constant, general multicolor tree transfer, Moore57, or Gilbreath conjecture.