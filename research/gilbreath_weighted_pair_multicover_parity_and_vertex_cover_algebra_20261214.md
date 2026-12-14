# Shared pair stencils: all integer edge demands reduce to the one- and two-cover prices

The shared pair [distance-graph clipping argument](https://github.com/eliottcassidy2000/math/commit/e5d1352e3c250a1c0874017bb132250b9710c356) uses regularity and uniform demand. There is a stronger reduction that needs **neither**, and works on finite boundaries and defects. The structural dictionary is [Herzog–Hibi–Trung's vertex cover algebra](https://arxiv.org/abs/math/0512423), especially Theorem 5.1 for unit edge demands and Theorem 5.4 for arbitrary demands on bipartite graphs. Here is a direct decomposition for arbitrary integer edge demands on any graph, followed by its exact stencil implication.

Let c_v≥0 be read prices and d_e≥0 integer demands. Denote by C_m the minimum of Σ c_v x_v over nonnegative integer marks with x_u+x_v≥m d_uv. Denote the fractional m=1 optimum by C_*. Then
```
C_(2q)   = 2q C_*,
C_(2q+1) = 2q C_* + C_1.
```
More than equality of prices holds: every m-cover literally splits into q two-covers and, for odd m, one one-cover. Thus every optimum splits into optimal pieces.

**Decomposition.** For m≥2 write x_v=m a_v+r_v, 0≤r_v<m. Remove the layer y_v=2a_v+1_{r_v>0}; leave z_v=(m−2)a_v+r_v−1_{r_v>0}. Both are nonnegative.
* For an edge with a_u+a_v≥d_e, the nonnegative residue terms give y_u+y_v≥2d_e and z_u+z_v≥(m−2)d_e.
* Otherwise feasibility forces a_u+a_v=d_e−1 and r_u+r_v≥m. Both residues are positive. The y layer has edge sum exactly 2d_e, and the z layer has sum at least (m−2)(d_e−1)+m−2=(m−2)d_e.

Iterate. Conversely, pieces add even if selected independently. It follows that C_(2q+r)=qC_2+r C_1 for r∈{0,1}.

**Why C_2=2C_*.** The fractional polyhedron with integer edge demands is half-integral. At a vertex, any component of tight edges either touches a pinned zero (integral values propagate), contains an odd cycle (half-integral values propagate), or it allows a nonzero opposite-sign perturbation of the two shores (impossible at an extreme point). In the last case there is no pinned zero. A nonnegative-cost optimum can be taken at a vertex, for example by bounding marks by max_e d_e, adding only integral pins to this argument. Doubling this vertex proves the claim.

**Periodic consequence.** For a shared set of pair distances, allow a different integer demand d_s at each distance and periodic nonnegative read prices. Let the density be the infimum of per-period prices over periods compatible with the price period. The same parity identity holds for these densities. The lower bound holds on each period; for the upper bound take near-optimal periods for C_1 and C_2, repeat to their least common multiple, and add. The fractional periodic density is simply mean read price times max_s d_s/2 for *constant* read prices: sum the rows at a maximum-demand distance; use a constant fractional assignment for the reverse bound. So even multiplicities incur no surcharge, and every odd multiplicity has exactly the same surcharge as multiplicity one, even when the distances demand different things. This is a raw-sampling result, not automatically a paired-read or prime-gap result.

**Equality in the unit-cost, unit-demand circulant.** On a connected nonbipartite regular graph, each optimal two-cover is the uniform vector of ones: summing forces every edge tight, and one odd cycle fixes the value. Thus every odd optimum there is q uniform layers plus the indicator of a minimum vertex cover, not merely that some optimum has this form. For an even demand every optimum is uniform. On a connected regular bipartite graph, the exact equality assignment is constant on each side with complementary values. The circulant conclusion applies componentwise, with isolated vertices omitted.

**A boundary-control example.** Take equal read prices on a triangle, with edge demands (1,2,2). The fractional optimum is (1/2,1/2,3/2), of price 5/2, while the integer optimum has price 3. Hence C_m=(5m+(m mod 2))/2. The half-unit defect persists exactly, not just asymptotically.
