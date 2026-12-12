# The three-core cutoff-eight slope is at least 28.4748, without a lattice assumption

The [three-core signed-shadow bound](https://github.com/eliottcassidy2000/math/commit/4ff17c77e972b2c034e66998193f0266dd842edb) gives 28 slots per mark and a lattice construction at 30. The gap for unrestricted packings is smaller:

    160000/5619 ≤ monomial population slope ≤ 30,
    160000/5619 = 28.47481758… .

The bound is valid even when the three tags change with the population; it is not an integer rounding of a lattice determinant.

## Keep the integral separation before comparing continuous densities

Use [Fermat's reduction](https://github.com/eliottcassidy2000/math/commit/cc2a741b7e14507a9c46ac57073bcbaa3937e8a3). If a monomial budget B handles r added square-zero marks with long cutoff D, its packed address intervals pull back to a set of centers in Z³ of density at least r/floor(B/D). Distinct centers u,v have d(u−v)≥4, where d(w)=max(Σ max(w_i,0), Σ max(−w_i,0)). This follows because d takes integer values and the forbidden half-height difference body has radius 3.

Now put a *continuous* tetrahedron 4Δ at every center, where Δ={x_i≥0: Σx_i≤1}. The interiors are disjoint: any overlap would give d(u−v)<4. The comparison uses 4Δ, not 3Δ; using the discrete radius in the volume would throw away the strict interior inequality. The tetrahedron volume is 64/6. This argument applies to arbitrary center sets, not only to sublattices. It is the unrestricted counterpart of the enlargement used for lattice packings by [Kovačević](https://arxiv.org/abs/2607.21037).

The rigorous translative upper bound of [Dostert, Guzmán, de Oliveira Filho and Vallentin, Table 2](https://arxiv.org/pdf/1510.02331#page=6) is below 0.3746 for a regular tetrahedron. An affine map transfers the same density bound to Δ. Therefore

    (64/6) · r/floor(B/D) ≤ 0.3746 = 1873/5000,
    floor(B/D) ≥ ceil(160000 r / 5619).

Combining with Gauss's explicit lattice upper bound gives the announced interval, still open at the upper end. The nonlinear cutoff is D(120+20r), so the present certified monomial penalty in the leading slope is at least 8.4748 slots per added mark.

For three core marks of any even cutoff P dividing D, the same reasoning places (P/2)Δ at each center and yields the uniform lower coefficient (2500/5619)(P/2)^3. This improves the lower endpoint of the normalized large-P interval to 0.444919…, while the known lattice construction gives the upper endpoint 49/108. The use of an external density theorem is explicit; no approximate optimization is needed for the rational consequence.
