# Conditional norm 120: a cubic-deficiency clique ledger

The [norm-118 exclusion](https://github.com/eliottcassidy2000/math/blob/912a875766e23fe9d438650e0e4e12d056aa9ecb/research/heraclitus_moore57_norm118_excluded_cycle_intertwiner.md) leaves squared norm 120 as the first next possibility after the projective plane. The [radius-two argument](https://github.com/eliottcassidy2000/math/blob/157a28fb667afc2447937d5f3553da7fb3d2754b/research/moore57-minus-eight-second-support-determinant-gap.md) still makes the support an induced 8-regular bipartite graph, now with 60 vertices in each shore. Each deficiency graph R is cubic. Let n_k count vertices outside the support with k neighbors in each shore (the two numbers are equal by the eigenvector equation).

Every outside vertex binds a k-clique in each deficiency graph: any two of its contacts in one shore have no other common neighbor by the Moore identity. Conversely every deficiency edge has exactly one outside vertex resolving it. So the two cubic deficiency graphs each have their edges partitioned into cliques of sizes 2, 3, and 4, with the same counts n₂,n₃,n₄, though the actual cliques can differ. Thus
```
n₂+3n₃+6n₄=90,
n₁+2n₂+3n₃+4n₄=2940,
n₀=280−n₃−3n₄.
```
The second equality counts the 49 available neighbors of each of the 60 vertices on a shore; the board outside has 3130 vertices. In a cubic graph two triangles sharing a vertex must share an edge, so the selected triangle cliques are vertex-disjoint. Each selected K₄ is an entire connected component. The all-K₄ list of 15 components is impossible: det(7I−R) has squareclass 2^15, since the spectrum on each K₄ is 3,−1,−1,−1; the Gram constant eigenvalue changes 4 to 64, a square ratio. Fourteen K₄ components force the same fifteenth by cubicity. Hence n₄≤13 and 3n₃+4n₄≤60, giving n₃+3n₄≤41 and **239≤n₀≤280**. If both deficiency graphs are triangle-free, the exact profile is (280,2760,90,0,0).

For a further independent constraint, put k(v)=k on each outside vertex. The Moore two-walk identity applied to the indicator of one shore gives
```
Σ_{w outside adjacent to v} k(w) = 60−9k(v).
```
Indeed all neighbors together contribute 60−k(v); the k(v) neighbors on the opposite support shore contribute eight each. Consequently, if e_k counts edges from a zero-contact vertex to outside vertices of contact count k, that vertex must satisfy Σ_{k=2..4}(k−1)e_k=3+e₀. In particular it cannot have only neighbors of contact counts zero and one. In the triangle-free deficiency case it needs exactly three more two-contact neighbors than zero-contact neighbors.

This is a necessary 120-chart obstruction/profile, not an exclusion of norm 120 or existence of the full graph. It translates a missing-edge register into a family of concrete outside contacts, preserving information not present in the deficiency spectrum.
