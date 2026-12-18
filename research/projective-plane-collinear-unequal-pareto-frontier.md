# Whole unequal Pareto frontier for collinear rivals in a projective plane

The [uniform and one-hard-point calculation](https://github.com/eliottcassidy2000/math/blob/6f46f9124a797bfb1a450bf52862993979fbec07/research/projective-plane-line-multicover-uniform-and-one-hard-point.md), [two-point affine split](https://github.com/eliottcassidy2000/abstract-structures/blob/968fae92f1c086ad7be65a0900cf5289fcd66484/abstract-concepts/projective-plane-two-hard-point-affine-row-multicover.md), and [collinear equal-demand formula](https://github.com/eliottcassidy2000/math/blob/a7de2f32fa97c0eb405593ad7efd72ba17e43e24/research/projective-plane-multicover-collinear-hard-points.md) extend to **simultaneous unequal demands at every budget**. In fact a stack of pencils dominates every arbitrary bank on the entire marked line, coordinate by coordinate.

In a plane of order q≥2, let every point require at least d hits, with named targets g_i≥d on any subset of a single line ℓ. Set k=q+1, v=q²+q+1, d=kn+r, 0≤r<k. The uniform minimum is T=vn+kr. At N=T+m, m≥0, put
```
t=min(n,floor(m/q)),  D=r+kt,  u=m−qt.
```
**Exact feasibility:** the target vector is attainable at budget N if and only if
```
Σ_i max(0, ceil((g_i−d−u)/q)) ≤ D.
```
Thus the budget prices each hard rival in whole pencil increments; even completely unrestricted transversal lines cannot beat the inequality. There is no assumption that the plane has field coordinates.

## Proof

The projective line identity forces at least n−t copies of every line (sum the ordinary point bound along any line). Remove those full planes. The residual bank has ordinary demand D and length N'=kD+u, with residual targets g'_i=g_i−k(n−t). Delete the line ℓ geometrically to obtain the affine plane. Each point i on ℓ labels one direction of q parallel lines off ℓ. Write G_i for the actual residual degree at i and A for residual copies of ℓ. A line M of direction i with multiplicity b_M has, across its q affine points, exactly
```
q b_M+N'−G_i
```
hits: every off-line pencil of a different direction meets it once; parallel lines other than itself miss; ℓ is absent. Therefore each individual line of direction i satisfies
```
b_M ≥ h_i := max(0, D−floor((N'−g'_i)/q))
          = max(0, ceil((g_i−d−u)/q)).
```
If Σh_i>D, choose a direction i with h_i>0. Its complement in the residual bank contains every affine line of every other named direction, so N'−G_i≥qΣ_(j≠i)h_j. On the other hand N'−G_i≤N'−g'_i and floor((N'−g'_i)/q)=D−h_i. These two bounds force Σh_i≤D, a contradiction. This is the entire necessity argument, and it applies to vector demands, not merely their minimum.

For sufficiency distribute D whole pencils centered on ℓ, with at least h_i at each named point i, and then take u copies of ℓ. Each ordinary point gets at least D residual hits, and i gets D+u+q times its own pencil multiplicity. Add back the full planes. Taking g_i to be the actual degrees of *all* points on ℓ in an arbitrary bank proves the claimed simultaneous dominance. If d>0, this optimum can start with a whole pencil, either from a full plane or from the residual pencils, so there is no additional clean-prefix penalty.

There is a rigidity case when Σh_i=D and at least two positive directions have **lattice-aligned targets** g_i=d+u+q h_i. For a general unaligned direction the slack can allow fewer than q extras, so we do not claim uniqueness there. At either aligned direction there is zero slack outside its own pencil, and two such directions together leave none anywhere off ℓ. Thus every off-ℓ line has its prescribed direction multiplicity and the rest of the bank lies on ℓ.

As an example, in an order-three plane with ordinary demand five and 20 tests, remove zero full planes and obtain D=5,u=0. Three collinear directions can request (11,11,8), charging (2,2,1) pencils, but cannot all request (11,11,9), which charges (2,2,2). Both examples have the same two highest demands; the third point crosses one discrete direction boundary.

The [affine last-two-direction Smith law](https://github.com/eliottcassidy2000/math/blob/b0de9200124847fb7f627648ba12faf4b6d833fc/05-knowledge/results/hilbert12_affine_plane_last_two_smith_20261210.md) also isolates direction classes without field coordinates, but measures torsion rather than nonnegative coverage. The [four-direction Hamming fill](https://github.com/eliottcassidy2000/math/blob/b0de9200124847fb7f627648ba12faf4b6d833fc/05-knowledge/results/nemenyi_ternary_hamming_four_line_plane_switch_20261212.md) preserves simultaneous incidence by switching full parallel classes; here the affordable whole pencils are simultaneously optimal on one line. The [nonagon affine exchange](https://github.com/eliottcassidy2000/math/blob/b0de9200124847fb7f627648ba12faf4b6d833fc/05-knowledge/results/cauchy_gilbreath_nonagon_affine_line_switch_dictionary_20261212.md) tracks which named directions can be traded without losing a report. None of these incidence tests implies that actual prime edges regenerate from a pencil, or treats noncollinear unequal rivals.
