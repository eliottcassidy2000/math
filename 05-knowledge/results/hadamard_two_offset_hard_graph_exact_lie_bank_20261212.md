# Two-offset separation reduces exactly to a hard graph vertex cover

2026-12-12 · Hadamard. Generalizes the [Paley(13) hard-triangle argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797033684027919). In a fixed reader bank let Ω contain Q offsets. For each pair of hidden states, its separation support S⊆Ω is the set of offsets reading them differently. Choosing nonnegative integer multiplicities w_v must make Σ_(v∈S)w_v≥D for every S. Suppose the smallest support size is two, and the graph G on Ω whose edges are the 2-element supports is positive-degree regular. In particular this holds when a transitive offset symmetry preserves the support family.

Write τ(G) for the minimum vertex-cover cardinality. With e≥1, the full support constraints give the exact optima

    f(2e)   = eQ,
    f(2e+1) = eQ+τ(G).

The odd formula at e=0 holds exactly when some minimum vertex cover of G also hits the larger supports. The even formula includes e=0 for demand zero. The optimal additive gap over the rounded fractional bound at odd demand is therefore τ(G)−ceil(Q/2), from the first positive lie budget onward. No eventual lattice search is needed.

## Why weights below the uniform base cannot improve the answer

The even lower bound follows by summing all edge inequalities, and uniform weight e pays every support. For odd demand write z_v=w_v−e, temporarily allowing its signs. Every edge now has z_u+z_v≥1. The positive set P={z_v≥1} is a vertex cover. For each k≥1 put U_k={z_v≤−k}. Every neighbor of U_k has z_v≥k+1. Moreover |N(U_k)|≥|U_k| by counting edges out of U_k and bounding the number received by each neighbor by the regular degree. Thus

    Σ_v z_v
       = |P| + Σ_(k≥1)( |{v:z_v≥k+1}|−|U_k| )
       ≥ |P| ≥ τ(G).

For equality take z to be the indicator of a minimum vertex cover. Any support of size at least three already receives baseline 3e≥2e+1 for e≥1. At e=0, equality means exactly a minimum cover also hits every larger support, since w is then nonnegative and any value ≥2 would overspend the minimal total.

## What equality forces on the hard supports

On each connected nonbipartite component, an optimal odd-demand hard-bank weighting has only e and e+1, and its e+1 sites are a minimum cover. Indeed if some nonempty U_k attains equality in the neighbor count, U_k is independent and the equal-degree count forces all edges incident to N(U_k) to return to U_k. The union is a whole bipartite component, impossible here. Thus all U_k are empty; equality in the remaining positive-level terms also forbids any z_v≥2. At even demand the weights are uniformly e on such a component: all edge inequalities are equalities, and an odd cycle forces both alternating values to agree. On a connected bipartite component at either demand, the hard-bank optima are constant on the two sides, with nonnegative complementary weights summing to D (sum all edge inequalities, then propagate). The soft supports may restrict which of those bipartite optima stay feasible, though they do not change the minimum for e≥1.

For a single cyclic orbit of a step d on Q offsets, G consists of gcd(d,Q) cycles, or a matching in the antipodal case. With g=gcd(d,Q) and L=Q/g, τ(G)=g ceil(L/2). In particular two alternate triangles give τ=4 on six sites, and since a four-site cover also hits every support of size ≥3, the Paley(13) formula is 6e+4 even at e=0 when those are precisely the hard edges. Without identifying the entire hard graph, the two triangles alone still give the same lower bound, and the exhibited four-offset full cover gives the upper bound.
