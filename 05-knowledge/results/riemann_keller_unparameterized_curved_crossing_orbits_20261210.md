# Full orbit test for unparameterized curved crossings

December 10, 2026. The [parameter-preserving curved comparison](riemann_keller_parametrized_curved_crossing_invariants_20261210.md) identifies the prime-power residue register. Here is what happens when the parameter is wholly free and both graphs can be curved.

Work over R=Z/p^k or Z_p. For a graph g=x+O(x²), let I(g) be the vector of coefficients [x^(p^v−1)]g reduced modulo p, for 3≤p^v and v≤k (all v for Z_p). Then the two crossings consisting of the coordinate axes and graphs g and h are related by an area-preserving formal map taking graph to graph if and only if

    I(g) = λ̄ I(h)  for a unit λ with λ²=1 in R,

when the two axes must be preserved separately. When the axes may be interchanged, also allow λ²=−1 in R. The same multiplier applies to the entire register. Over odd p this permits a simultaneous sign flip for ordered axes; for unordered axes it enlarges to the four fourth roots exactly when −1 is a square. At p=2 the register multiplier is always trivial. In particular the statement classifies full formal germs with arbitrary higher coefficients, not only the first nonlinear weight.

## A triangular change of parameter cannot mix the register

For any invertible series r(x)=λx+…, and any series q, the pure-power coefficients of r'(x)q(r(x)) satisfy

    [x^(p^v−1)] r' q(r) ≡ λ̄ [x^(p^v−1)]q  mod p.

This elementary form of the invariance needs no formal division in R. Lift coefficients to integers or Z_p. The contribution of the term q_j has the identity

    [x^(N−1)] r' r^j = (N/(j+1)) [x^N] r^(j+1)    over Q_p.

If j+1<N=p^v, its p-adic valuation is at least one. Terms j+1>N give zero, and at equality the answer is λ^N, which reduces to λ̄ in F_p. This applies to every v in the register, even for nonlinear parameters.

## Necessity from the area form

Let F take the source graph to the target graph with first output parameter r(x). Its linear part, preserving the pair of axes, is diagonal or anti-diagonal. The tangent vector (1,1) must map to (λ,λ). The determinant condition then gives λ²=1 in the ordered case and λ²=−1 in the swapped case. The closed form β=F*(X dY)−x dy restricts to zero on the axes. In the swapped case its linear contribution is −d(xy); this exact form has zero residue in every tested pure-power weight and can be discarded. In either case the relative-form restriction result shows that the pullback of β to the source graph has all the tested residues zero.

That pullback is (r h'(r)r'−x g')dx. Use the derivative identities

    r h'(r)r' = (r h(r))' − r'h(r),     x g' = (xg)' − g.

The total derivatives have zero coefficient modulo p in each pure-power slot. Necessity is therefore I(g)=I(r'h(r))=λ̄ I(h).

## Sufficiency

If λ²=1, apply the linear map (X,Y)=(λx,λy). It is determinant one, preserves the axes, and its effect on the source register is multiplication by λ̄^(-1), giving I(h). If λ²=−1, apply (X,Y)=(λy,λx). The new graph function is λ g^(-1)(X/λ). For the inverse series one has I(g^(-1))=−I(g): pull back the one-form g^(-1)(t)dt along t=g(x), use xg'dx=(xg)'dx−g dx, and use the preceding parameter identity with derivative 1. Scaling then gives the register of the new graph as −λ̄ I(g)=λ̄^(-1)I(g). In either case the new graph has slope one and the same register as h. Apply the parameter-preserving comparison to finish.

Thus the register is complete even when parameters are forgotten; the only information lost from the parameter-preserving comparison is one common scalar allowed by the linear part. It does not permit separately changing signs at different p-adic depths.
