# Which Gaussian translations preserve the Ulam height?

The [pinned CP-108 height laws](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/cfdeba9040f1c585722c84ce6d0e01833cf04a0f/research/intrinsic-comparison/ulam-height-laws.tex) prove convexity in the column shifts (equation 2), and translate arbitrary finite rank expressions by Gaussian shifts coming from a disjoint common chain (equation 4). The stated height invariance is for one identical extra path on all columns. The exact equality boundary is larger: **independent matroid components may have different translations, but a circuit cannot have different translations on its columns.** A covariance that violates this raises the height strictly at *every* initial shift, even if the original flags are incompatible.

This is a deduction from CP-108's conditional field framework, not an existence result, an additional Lean theorem, or a construction of geometric Frobenius transport.

## A finite polytope controls the invisible directions

Write M for the ordinary column matroid of the spanning list (v_i) in K^r. In CP-108's allocator write m_i=ν_i(R) and I(ν)=Σ_i ∫t dν_i(t). Then
```
J(β) = max_(ν feasible) [I(ν)+β·m].
```
The projection of the feasible set to m is exactly the matroid base polytope. In one direction set the thresholds to −∞ in a subset S and +∞ outside S: m(S)≤rank_M S, with m≥0 and m(all)=r. These are the base-polytope inequalities (equivalently, greedy linear optimization on subset ranks gives maximum at a basis). In the other direction, for each basis B allocate its entire measure μ_i on columns i in B and nothing on the others. For every threshold the sum along the independent columns in B is direct and contained in the full column sum, so this allocation is feasible. Convexity of the feasible set includes their convex hull.

Define L to be the directions z with z·1_B independent of the basis B. By basis exchanges L consists exactly of functions constant on the connected components of M, including isolated loops and coloops. Indeed, to exchange two distinct elements i,j of a circuit, extend the circuit with i deleted to a basis, then exchange j for i. This forces z_i=z_j. Conversely basis-exchange paths preserve the sum when all such equalities hold. For z∈L the height is affine:
```
J(β+z) = J(β) + Σ_components C rank_M(C) z_C.
```

## Centered Gaussian shifts: an if-and-only-if, with a witness

Let G be the centered Gaussian vector of CP-108, possibly singular, for a disjoint comonotone block. Equation 4 applied to the column sum and integrated gives J_new(β)=E J(β+G). Fubini is justified by the original absolutely integrable profile and the fact that shifting an individual threshold by G_i changes the integrated absolute rank by at most |G_i|: use the single-input rank bound and integrate the cut-law mass in the moving interval. Summing over columns has finite expectation.

If G is supported in L, the affine change above has mean zero. Otherwise fix any optimizer ν₀ at β and its mass m₀. Some basis B has (1_B−m₀)·G of nonzero variance: if every one has zero variance, all basis differences annihilate the Gaussian support. Put
```
d_B = J(β) − Σ_(i∈B)[β_i + ∫t dμ_i(t)] ≥0,
σ² = Var((1_B−m₀)·G) >0.
```
The original optimizer remains a candidate, as does the feasible basis allocation. Taking their maximum at β+G and subtracting the first gives the quantitative certificate
```
E J(β+G) − J(β) ≥ E(σ Z−d_B)_+
                 = σ φ(d_B/σ)−d_B[1−Φ(d_B/σ)] > 0.
```
Here Z is standard normal and φ,Φ are its density and distribution function. It is enough to exhibit one basis with σ>0. Thus equality at **even one** β is equivalent to invariance at all β. In the path description the test is especially short: for columns in the same component,
```
Var(G_i−G_j) = ∫ (y_i^*−y_j^*)² = 0.
```
Only the entropy quantile marks matter here; the literal paths need not coincide. The test can be run on circuit exchanges, without enumerating every basis. It also compares two smoothing covariances: if Σ₂−Σ₁ is positive semidefinite, add an independent Gaussian of that covariance, condition on the first noise, and use the same criterion for strict increase.

## Two test cases, and the boundary of the transfer

- For two identical nonzero columns with zero flags, J(β)=max(β₁,β₂). At β=0, G=(Z,−Z) gives E|Z|=sqrt(2/π), while G=(Z,Z) gives zero. The first is an actual allowed signed single-block noise (after scaling its uniform digit). Thus matching marginal variances does not guarantee invariance.
- For two independent columns both are coloops, so arbitrary centered Gaussian shifts preserve the height. More generally arbitrary common shifts per matroid component suffice, even if correlated across components.

## Tournament encoding: which orientation can this height see?

If the columns are the signed incidence vectors e_i−e_j of the complete graph oriented as a tournament, reversing an edge multiplies its column by −1. Each column image v_i U_i is unchanged as a subspace. Thus the **entire** rank profile R and height J, with flags fixed on named unordered edges, are unchanged by every edge reversal. The columns span the sum-zero subspace, which is the ambient space used here. For at least three vertices the graphic matroid is connected: incident edges share a triangle, and incident edges link the entire edge set. Hence the only invisible Gaussian directions for this particular encoding are common shifts, even though every orientation is already invisible for the separate sign reason. A tournament metagraph test needs data that distinguishes the two orientations, not just their incidence-column spans. Neither blindness statement applies to arbitrary adjacency-based encodings.

[Scalar Frobenius gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/b72f80722442b6b3563ecf1b5f3b981bece3eada/translations/absolute-shtuka/scalar-three-node-frobenius-gluing-test.md) supplies the warning that numerical success is not transport. [The angular conic](https://github.com/eliottcassidy2000/abstract-structures/blob/b9f100e592193f7ba81cbe7f178641060af9a433/translations/absolute-shtuka/angular-conic-couples-child-fibers.md) supplies a separate example of local tests missing a joint relation. [The Smith sign-run ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/96a8fca6f336c8ea40c4d69a4303e2cc299b7310/translations/absolute-shtuka/rational-spectrum-probe-sign-run-ledger.md) separates exact reconstruction of a numerical profile from its marked object. Here the circuit condition describes precisely the Gaussian directions invisible to this scalar height. It does not attach local lattices, identify a reduction morphism, or verify the A5 product inequality in the source.
