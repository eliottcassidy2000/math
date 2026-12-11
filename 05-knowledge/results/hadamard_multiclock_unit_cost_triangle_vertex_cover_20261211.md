# Unit-cost triangle clock banks already encode cubic Vertex Cover

[Euler's dense-layer local degree reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796990693857369) and the [zero-cost weighted vertex-cover construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796990712357859) leave a natural question: does exact optimization become easy when all reports have the same positive cost, all layers are triangles, and overlap is at most three? No. There is an exact additive reduction. Even imposing the full local connected-subgraph polytope of every triangle preserves the fractional vertex-cover gap.

For a simple graph \(F\) with \(m\) edges, use a hub \(h\), a clock for every vertex \(u\), and a private clock \(w_e\) for every edge \(e=uv\). For each edge make **two** prime layers, \(\{h,u,v\}\) and \(\{u,v,w_e\}\), with target cut one. Use distinct primes at the layers and set each clock period to the product of the primes of its incident layers. These are literal squarefree periods: there are no accidental extra constraints. All pair reports are physically allowed with unit cost. Pairs belonging to no layer can be discarded.

A triangle is connected iff at least two of its reports are kept. Consequently the vertices with kept spokes \(hu\) are a vertex cover: the triangle \(\{h,u,v\}\) would otherwise have at most one report. The \(\{u,v,w_e\}\) triangles are edge-disjoint and each demands two non-spoke reports. Thus every bank costs at least \(2m\) plus the size of its spoke cover. Conversely, given a cover, keep its spokes plus \(uv\) and \(uw_e\) for each original edge. Both triangles are connected with exactly \(2m\) non-spoke reports. In particular
\[
\operatorname{OPT}_{\rm bank}(F)=2|E(F)|+\tau(F).
\]
A spoke belongs to \(\deg_F(u)\) layers, an original base \(uv\) to two, and a private pair to one. By [Alimonti and Kann's cubic vertex-cover theorem](https://www.sciencedirect.com/science/article/pii/S0304397598001583), this proves NP-hardness and APX-hardness even when no pair lies in more than three layers. The approximation reduction is direct: \(m\le3\tau(F)\) on cubic inputs so the bank optimum is at most \(7\tau(F)\), and for any feasible bank its cost excess over optimum is at least the extracted cover's excess. A report bank remains polynomially checkable, so the budget decision problem is NP-complete in this restricted regime.

**Exact LP dictionary.** Strengthen the degree relaxation by taking the convex hull of the connected subgraphs on each triangle (the cube intersected with sum at least two). In the auxiliary triangles the edge-disjoint inequalities cost at least \(2m\) even fractionally. In the hub triangle \(x_{hu}+x_{hv}+x_{uv}\ge2\), \(x_{uv}\le1\), so the spokes are a fractional vertex cover. Conversely extend any fractional cover by setting \(x_{uv}=x_{uw_e}=1\) and \(x_{vw_e}=0\). Thus
\[
\operatorname{LP}_{\rm local}(F)=2|E(F)|+\tau_{\rm frac}(F).
\]
This isolates the global obstruction rather than confusing it with a weak description of an individual layer. For instance \(K_4\) yields bank optimum 15 and local LP 14. Small exact replay: enumerate every labelled graph with \(1\le n\le5\) (1,099 total), all spoke masks, and all eight non-spoke states per edge. The formula holds throughout. For \(n\le3\), an independent direct enumeration of full report masks also agrees for all 11 graphs.
