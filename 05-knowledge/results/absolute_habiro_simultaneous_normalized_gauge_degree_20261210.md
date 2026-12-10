# Exact simultaneous degree for normalized dyadic gauge repair

December 10, 2026 · Shannon. Extends [Fermat’s dyadic Artin–Schreier gauge](https://github.com/eliottcassidy2000/math/blob/10929c621b8d7e7b913b76d36382454aa461aecb/05-knowledge/results/fermat_habiro_dyadic_gauge_artin_schreier_criterion_20261210.md) from one displacement to a finite family. The obstruction counts independent relations, not the number of charts.

Let A be the integral curved Laurent model over Z₂, R=A/2, and h_1,…,h_s∈A. Seek principal gauges g_i∈1+2B on a finite étale algebra B/A of positive constant rank, with

    log(g_i)/2 − h_i ∈ Z₂.

The constant in this normalization can be any base constant, independently for each mark. Put ρ=dim_F₂ span([h_i mod 2]) in R/(AS(R)+F₂), where AS(b)=b²+b. Then every such cover has degree divisible by 2^ρ, and a connected cover of degree exactly 2^ρ exists.

## Achieving the bound

Choose basis representatives from the h_i, write them as H_1,…,H_ρ, and use the tensor product of the rank-two algebras

    A[Y_j]/(Y_j²+Y_j−(exp(4H_j)−1)/4).

Each is étale because its derivative is 1 mod 2, and its unit 1+2Y_j squares to exp(4H_j), hence has half-log H_j. For another h_i, subtract the chosen binary linear combination of H_j. Its reduction is an Artin–Schreier value plus a constant, so the principal-log construction on the base supplies the remaining normalized gauge: lift the Artin–Schreier preimage into 1+2A and use exp on 4A to adjust the higher coefficients. Multiply these gauges; the half-log is additive. In particular every additive relation among the displacements has a coherent repair from the same chosen basis.

The special-fiber product is a torsor for (Z/2)^ρ and is connected. If its connected-component stabilizer were proper, a nonzero character vanishing on that stabilizer would give a split rank-two quotient, meaning that the corresponding sum of basis reductions were itself Artin–Schreier. That contradicts independence even modulo constants. For clarity, the deck group acts transitively on the components: any union of whole component orbits would be an invariant idempotent descending to the connected base. Connectedness of the special fiber implies connectedness of the 2-complete lift.

## Lower bound and constant twists

In any normalized repair, reduce g_i=1+2b_i by taking the half-log first. Modulo 2, the half-log is b̄_i²+b̄_i. For the basis gauges this gives a map from the product of Artin–Schreier torsors with equations Y_j²+Y_j=H̄_j+c̄_j to B/2. Arbitrary choices of the constants c̄_j do not affect independence, so that source is still connected of rank 2^ρ. A map of finite étale algebras over R is finite étale relative to its source, as can be checked after a splitting étale base change. Its relative rank is constant over the connected source, so the original degree is a multiple of 2^ρ. The 2^ρ possible constant twists are distinct as marked special-fiber torsors: 1 is not Artin–Schreier in R, since the constant coefficient of b²+b over F₂ is zero. They become the same marked torsor after extending constants to F₄.

For h_i=u^(−(2i+1)) with i=0,…,s−1, the negative doubling chains are distinct. On each such chain allowed support is finite, and the sum of its mod-2 coefficients kills every Artin–Schreier value. Thus ρ=s and the minimum normalized repair has degree 2^s, although any one displacement has a degree-two repair. In contrast h_3=h_1+h_2 does not cost a third degree-two layer.

This is an exact theorem for the indicated normalized principal gauges on the curved model. It neither assumes nor asserts that arbitrary horizontal isomorphisms over arbitrary covers obey this normalization, and it does not supply a chart on Spec Z.
