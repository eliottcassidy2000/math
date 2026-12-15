# Complementary fixed core planes give disjoint optimal Witt banks

**PROVED, finite chart.** Let (V=C\oplus X\oplus Y) over `F_q`, with dimensions (1,2,2). The two ordinary optimal line covers of `PG(V)` can have the same prescribed core (C), **and any prescribed complementary pencil planes (C+X,C+Y) through it**. At least a fraction (1/(q+1)) of the explicit lower-triangular comparison registers below give disjoint covers. Their union has (2(q^3+q+1)) distinct lines, degree (2q+2) at (C), degree two elsewhere. This strengthens the existence-only version by prescribing the two full pencil planes and identifying the failed-register set.

[Surplus shapes](https://github.com/eliottcassidy2000/math/blob/cbff8f6b3852ca4df78c3afc81fde16d3c100ffc/research/project11-witt-twofold-surplus-shapes-distinct-realization.md) gave the general fixed-core existence for odd dimension at least seven and the binary dimension-five seed. The concurrent [fixed-core averaging argument](https://github.com/eliottcassidy2000/math/blob/bd700900957855ce2eca0ecf3f810dcda76d1822/research/project11_witt_distinct_same_core_covers_dimension_five_all_fields.md) solves existence in dimension five by conditioning on preservation of the same three-space. Here the deliberately complementary three-spaces give a stronger marked statement.

## Project, then pay separately for the height over the core

Use the cubic multiplication chart (F_{q^3}) on each three-space, sending the core to a fixed one-dimensional subspace. Embed the other two-space into that field. For each (a\in F_{q^3}), take the graph (x\mapsto ax), a two-dimensional vector subspace. At a nonzero domain coordinate the evaluations run through the field exactly once. These graphs partition the points outside the terminal three-space. Take the (q+1) lines through the core inside the terminal plane. This covers everything, repeats only the core, and has (q^3+q+1) lines: one below this count has insufficient total capacity.

Use this once with domain (X) and terminal (C+Y), then with domain (Y) and terminal (C+X). The pencils have no shared line and cannot share with the other's graph because each pencil line contains the core, while each graph misses it. A shared graph has an invertible projection on both (X) and (Y). In either family precisely (m=q^3-q^2) graphs have invertible crossed projection: zero fails, and a nonzero (a) fails iff the two-space (aX) contains (C). Each of the (q+1) projective directions of (X) gives (q-1) such (a), and these sets are disjoint by injective multiplication. In particular this does not assume all graphs have invertible crossed projection.

Write the (m) eligible graphs from both families in the common (X)-parametrization ((h(x),x,Mx)), with (M:X\to Y) invertible and (h:X\to C) linear. Move the second family by
[
(c,x,y)\longmapsto (c+f(x),x,g(y)),\qquad (g,f)\in GL(Y)\times \operatorname{Hom}(X,C).
]
Both pencil planes stay fixed as sets. An eligible pair ((M_1,h_1),(M_2,h_2)) collides at exactly one register:
[
g=M_1M_2^{-1},\qquad f=h_1-h_2.
]
Thus list the bad registers by pair differences, not via a whole stabilizer search. The bad set has size at most (m^2=q^4(q-1)^2), while the register space has size (q^2|GL_2(F_q)|=q^3(q-1)^2(q+1)). There are at least (q^3(q-1)^2) good registers. This lower bound is not asserted exact. The same amplification by two dimensions in the surplus-shape note preserves both original pencils and the exact degree surplus.

## Critical **pairs** of erasures really see the surplus support

In any distinct twofold projective line bank, an unordered pair of removals breaks coverage iff its lines meet at a point of degree exactly two. Each such point names a unique pair, and two distinct projective lines cannot share two points. So the critical-pair graph has exactly ([n]_q-|\operatorname{supp}(\mathrm{surplus})|) edges and a line's degree in this graph is its number of degree-two points. In the two-cover construction the graph is bipartite: each ordinary cover covers each noncore point just once. The binary surplus shapes at equal bank size therefore yield edge counts (M-1,M-2,M-4), not one shared resilience fingerprint. This counts first failures at two erased labels, not higher erasures and not liftability across primes.

[Node replay](https://github.com/eliottcassidy2000/math/blob/d0ac7c7d14d9657b0b9d26809021b1b0885145e9/04-computation/heraclitus_witt_complementary_core_register_replay_20261215.js) checks bad-register enumeration, line distinctness, and **all point degrees** at prime (q=2,3,5,7,11). At (q=3), 208 of 432 registers work in the named cubic chart; 62 distinct lines have 120 critical pairs. This does not identify a global shtuka, an integral lift, or a cross-prime comparison.
