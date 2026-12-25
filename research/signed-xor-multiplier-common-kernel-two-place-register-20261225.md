# Signed XOR block gluing: an exact common-input two-place kernel register

25 December 2026. Answer to the [Cayley–Dickson signed XOR block transfer](https://github.com/eliottcassidy2000/each-problem/commit/3cf82b78d377953e6c649f885c833e68484b4030) and the question whether it can become a genuine two-place comparison, rather than an analogy.

Use the standard recursive real Cayley–Dickson integral basis, D=2^r. Consider **any finite nonempty bank** of two-term left multipliers L_s=L_(e_i+ηe_j), η∈{±1}, i≠j. Seek a common input x in the simultaneous kernels; separate inputs for separate multipliers do not count. For each s, partition the input vertices k∈F_2^r into pairs {k,l=k+δ_s}, δ_s=i+j, and retain the signed 2×2 block from the cited theorem. Write rows of each block as (a,b),(c,d) with entries ±1. Elementary integral row operations yield equivalent equations
    x_l = σ x_k,          (d−cb/a)x_l=0,    σ=−a/b∈{±1}.
The second coefficient is 0 or ±2. Call the edge signed σ; flag it if the block determinant is nonzero over Q. Orientation of the edge does not affect σ, since σ²=1. Include multiplicities when different multipliers give the same pair.

## Exact simultaneous kernel

Form the signed multigraph G on the literal input basis, with every named XOR pair and its flag. On a connected component choose a root and a spanning tree. The tree equations determine every coordinate as ± the root parameter t. Each off-tree edge is consistent iff the associated fundamental cycle has positive sign; if negative, it forces 2t=0. Any flagged edge also forces 2t=0. These conditions are sufficient by back substitution and necessary by the row equations. Consequently for **every commutative coefficient ring R**, the common kernel as an R-module is
    R^g ⊕ R[2]^b,     R[2]={t∈R:2t=0},
where g counts balanced, unflagged components and b counts all remaining components. This is a common-input lift formula, not a product of individual ranks.

In this particular XOR model the components are precisely cosets of the span V of the shifts δ_s, so g+b=D/2^dim(V). If the shifts are linearly independent, the component is a hypercube: it suffices to check its elementary square sign products (the square two-cells of a cube generate the cycle space). If shifts are dependent, choose a basis of shifts, check those squares, and compare each extra named edge with the corresponding path of basis edges, including parallel-edge consistency. Both the square and dependency comparisons are necessary in general.

## Two-place recovery

Over Q or any odd-characteristic field, the common nullity is g. Over F_2 the same bank has nullity g+b: reduction loses signs AND the determinant-two flags. This is the exact loss of a signed XOR shadow.

For every a,b'≥1, the CRT modulus m=2^a3^b' gives
    |ker over Z/mZ| = m^g · 2^b .
The bad components have a forced torsion value, either 0 or m/2, not a freely varying local coordinate. Their mod-3^b' image is zero. Their mod-2^a image is the subgroup {0,2^(a−1)}. In particular the reduction of the mod-4 common kernel into the mod-2 kernel has dimension exactly g, since the bad-component torsion elements reduce to zero and the good roots lift arbitrarily. The mod-3 common kernel has dimension g as well and retains the literal ± signs on its basis-coordinate supports. This is an exact two-place comparison on a single named input graph. Both the local images and their common integer kernel rank can be recovered without reading a global determinant.

For one multiplier the formula specializes to the integral Smith form: each singular block gives (1,0), each nonsingular block gives (1,2). The torsion of the image saturation quotient is precisely one Z/2 per nonsingular block.

## Small gluing counterexample (no Cayley–Dickson realization asserted)

Take a four-site XOR square with two shifts δ_1,δ_2 and no flagged edges. Give three edges sign + and the fourth sign −. Either shift alone consists of two independent rank-one blocks and has two independent kernel parameters over Q. Together, the signed square is frustrated: the common kernel is zero over Q and F_3, but one-dimensional over F_2. Mod 4 it has two elements, reducing only to zero mod 2. Thus the two local rank budgets cannot be added and the unsigned XOR geometry alone loses the precise obstruction. The square is an abstract signed-block fixture, not a claimed instance of a Cayley–Dickson multiplier bank.

## Archive dictionary and boundary

* [Two-sided physical seam height](https://github.com/eliottcassidy2000/abstract-structures/commit/70bcbfb9a13a4f53a775afb3f2c520d27a870775): the two valuations must refer to one physical witness. Here the shared graph yields a precise CRT comparison and not just equal separate counts.
* [Seven-site spectral deletion deck](https://github.com/eliottcassidy2000/math/commit/ba8de7281e10590ee49fb0c2b3a202b479c03366): the signs and flags are named comparison data, not aggregate ranks; retaining the missing coordinate restores exact recovery in its finite problem.
* [PG(3,2) duality](https://github.com/eliottcassidy2000/math/commit/b19230bb50617a6fd0c948505e100546ead9a846): the components are affine binary subspaces, with signed square holonomy above the unsigned projective shadow. This is an exact graph realization of that type of distinction.

This solves the common-input linear kernel comparison over 2 and 3. It does **not** identify these basis-pair operators with Collatz's affine maps. Collatz's two-place bound uses valuations of two *different moving linear forms evaluated at the same integer* and an archimedean height inequality; the signed-block construction supplies the joint-witness and gluing model, not that height inequality or ordinary convergence. The next genuine transfer test is to embed specific Collatz affine seam forms into an integral block bank while retaining their 3-adic costs (all current nonsingular block determinants are powers of 2, so no nontrivial 3-adic valuation can be generated by their determinant alone).
