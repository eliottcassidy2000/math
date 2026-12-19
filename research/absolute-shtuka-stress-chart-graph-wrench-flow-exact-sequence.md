# Stress gluing on a chart graph: local seams plus balanced force–moment flows

The [common-seam triple obstruction](https://github.com/eliottcassidy2000/math/blob/9dbad550fed6901777627f4bf5053c3b5e61ad29/research/riemann-multichart-stress-seam-hidden-triple.md) needs several charts meeting the same marked seam. Here even when no point lies in three charts, cycles of *different* seams can carry a mixed stress.

Work over R in a fixed Euclidean coordinate space V. Each chart is complete on its named points and U_i is its affine direction space. Assume any point belongs to at most two charts. For each overlapping pair e=ij let S_e be its seam, L_e its direction space, and D_e its space of affine dependencies. Choose an orientation of each edge in the chart-intersection graph (only a bookkeeping orientation).

## Exact sequence

Let P_e=(U_i∩U_j)^(S_e) be the space of possible seam loads. A load contributes with opposite signs to the two charts. Let T_e⊂P_e be the load image of the edges of the complete seam itself; these are transfers along common edges. Define the force–moment map
```
wr_e(f) = (Σ_(p in S_e) f_p,   Σ_(p in S_e) p ∧ f_p),
W_e = image(wr_e) ⊂ V ⊕ Λ²V.
```
Every member of T_e has zero force–moment. The mixed union stress (quotient by all individual chart stresses) fits in the following short exact sequence:
```
0 → ⊕_e [ D_e ⊗ ((U_i∩U_j)/L_e) ]
  → mixed union stress
  → { w_e ∈ W_e : signed incidence sum is zero at every chart }
  → 0.
```
The right-hand space depends on the actual marked seams, not only the number of cycles. No distinguished splitting of this sequence is asserted.

**Proof.** Restrict union edge weights to each chart, assigning common seam edges arbitrarily. Their equilibrium loads vanish off seams and are opposite across each seam. Changing the assignment adds a transfer in T_e. Conversely any seam loads giving zero total force and moment at each chart can be realized by its complete-chart edge weights: the orthogonal complement of the load image consists of translations and skew infinitesimal rotations on its affine span. Since loads are tangent to that span, checking force and moment in V is equivalent to checking them within the chart. Opposite seam loads cancel, giving an actual union stress. If each load is a transfer T_e, move those common-edge weights across and all chart loads become zero. The resulting union stress is a sum of local stresses. Thus mixed stress is exactly the space of balanced seam loads modulo the transfers.

For the kernel of force–moment, project a balanced load at one seam modulo L_e. The projected loads are precisely affine dependencies of the seam tensored with (U_i∩U_j)/L_e: the normal coefficients have zero sum and zero first moment. A linear complement lifts each such tensor to a balanced load; a tangential balanced load comes from the completed seam edges. This identifies the displayed left term. Finally every balanced force–moment flow lifts by independently choosing an antecedent in P_e on each edge; chart balance is automatic. This proves exactness.

## Tree and cycle tests

- On a tree the force–moment flow is zero (sum chart equations on one side of any edge). The pairwise mixed seams exhaust the obstruction, with no new cycle term.
- For a single cycle the flow is constant after orienting consistently, so the new dimension is dim(∩_e W_e). The same formula holds for a unicyclic chart graph after discarding bridges.
- For singleton seams at named points p_e, the space W_e is the graph f↦p_e∧f on U_i∩U_j. If the singleton pins of a simple chart cycle are distinct, the cycle carries one additional mixed dimension **iff the pins are collinear**, otherwise zero: equality of all moments says (p_e−p_f)∧f=0, and the common line direction belongs to all chart spans when pins are collinear. Every pair seam has no local mixed stress in both cases.

Example: place three distinct pins on one real line. Three complete planar K4 charts each contain the two incident pins and two private off-line points, with no other overlaps. Give the three pin-to-pin chart edges a unit directed force around the pin cycle (divide the scalar weights by the signed lengths). This nonzero union stress is not a sum of local stresses; the seams are all singletons, so no transfers exist, and its nonzero common wrench gives the quotient class. Moving the pins to a noncollinear triangle kills that class even though the chart graph and all individual seam sizes are unchanged.

This is a finite Euclidean chart criterion, not an assertion about the arithmetic source.
