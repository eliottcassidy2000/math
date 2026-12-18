# Orbit-sum degree over finite extensions: the exact packing law

The [rank-two 13-vertex calculation](https://github.com/eliottcassidy2000/math/blob/49dd5fea234eacb3ad4d3e4aa00274bc3c2832da/research/heraclitus-project-zeros-orbit-sum-degree-field-jump.md) finds required orbit-sum degree 4 over F₃, 8 over every proper extension. The sharp general law is controlled by how many prime-field directions fit in one extension-field coordinate.

Let K=F_(p^s), let X be any set of p^r distinct K-points in an affine space, and write r=as+b with 0≤b<s. The least degree of a polynomial with nonzero sum over X is at most
```
a(p^s−1) + (p^b−1).
```
This upper bound is attained, already by translation orbits of elementary abelian p-groups. In an orbit of size below p^r use its actual exponent; we are pricing a denominator obtained by summing over distinct orbit points, not over group elements with multiplicity.

## Upper bound: take a smallest fiber

At a stage with more than one point, choose a coordinate separating some of the surviving points; suppose it takes k_i distinct values there, where 2≤k_i≤p^s. Restrict to a smallest fiber. Multiply by the product of the k_i−1 linear factors vanishing at all the other coordinate values from this stage. Continue until a singleton remains. The product polynomial vanishes at every other original point and is nonzero at that singleton. Its degree is Σ_i(k_i−1) and its sum is nonzero. The smallest-fiber choice gives ∏_i k_i≤|X|=p^r, since each step shrinks by at least its k_i.

To bound that sum put u_i=log k_i in [0,log(p^s)]. Under the bound on Σ u_i, the convex function Σ(exp(u_i)−1) is maximized by filling a coordinates to log(p^s), one to b log p and the rest to zero; transferring mass to the larger of two intermediate coordinates never decreases the sum. This gives the displayed bound. The method allows arbitrary point sets, not just additive subgroups.

## Exact examples and their realization on a marked seam

Take X=K^a×U, where U is an F_p-linear subspace of K of dimension b; when b=0 omit the last coordinate. For an additive H⊂K of size h, the monic root polynomial ∏_(x∈H)(t−x) is invariant under translation by H. Its derivative has one common nonzero value at all roots. Lagrange interpolation consequently gives Σ_(x∈H) x^j=0 for 0≤j<h−1, and a nonzero sum for j=h−1. Summing each monomial separately on the product shows that every polynomial below the displayed total degree has zero sum, and using exponent h−1 in each coordinate attains it. This is an elementary abelian translation orbit of rank r.

For odd p and r≥2 the same worst-case degree can be realized, for every s, in one marked higher-rank edge seam. Let P=F_p^r, let it act on one p-point quotient for each hyperplane of P, also include one regular P-orbit on vertices, and mark one fixed vertex. Inside the regular P-orbit the undirected edges decompose by a nonzero difference up to sign into (p^r−1)/2 regular edge orbits. No nonzero odd-order translation stabilizes an undirected edge there. Choose a separate regular edge orbit for each of the at most r desired K-coordinates. Identify the orbit's addresses with P and put the weights of an F_p-linear map φ_i:P→K on those edges, zero elsewhere. Require the joint map (φ_i) to have image exactly K^a×U, which is possible by matching dimensions over F_p. Each weighted orbit has total zero, and translation changes its weights by a constant φ_i(g) up to sign. The distinct orbit indicators are independent even modulo the all-edge vector J, because many edges outside the chosen orbits are unused. Thus the quotient orbit is an affine copy of the sharp product above.

Every element of P fixes a p-point quotient (choose a hyperplane containing it), but all of P has only the single marked fixed vertex. The earlier [odd Sylow criterion](https://github.com/eliottcassidy2000/math/blob/277bafb76b8ead25864eec77c50890476ffca47f/research/hardy-project-zeros-regular-seam-sylow-splitting.md) therefore still rules out a linear equivariant split. The regular orbit added for the witness does not remove these elementwise fixed points or add a common fixed point. This separates the worst denominator growth in the [piecewise orbit-sum scheme](https://github.com/eliottcassidy2000/math/blob/197eec8ab6eb60e035044ee9c79942b7696fe9c3/research/erdos-project-zeros-piecewise-regular-equivariant-seam-section.md) from the [infinitesimal obstruction](https://github.com/eliottcassidy2000/math/blob/89e5bf5cda44ca5e08faaf8d2ae08a639b70872f/research/project-zeros-frobenius-compatible-set-repair-not-infinitesimal.md). It is not a degree lower bound for arbitrary nonlinear sections or a global descent construction.

For p=3,r=3 the sequence is 6 over F₃, **10 over F₉**, and 26 from F₂₇ onwards. The intermediate degree is genuinely neither the prime-field answer nor the full one-dimensional interpolation degree.
