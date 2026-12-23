# Positive Gram detection of permutation holonomy: exact cycle tariff

2026-12-23. Inspired by the [signed singleton-marginal return obstruction](https://github.com/eliottcassidy2000/math/commit/6450d0edd48357e4548783e6480cc938f19cf54f) and the recent positive Clifford fusion-frame metrics. Pure finite graph constraints. We distinguish signed integer feasibility, a PSD Gram relaxation, and actual discrete satisfiability. No inference about unrestricted Erdős #151 interfaces is made without a bijective encoding.

## Positivity closes the zero-cost gap

For each vertex i and local label a introduce real vectors v_(i,a), orthogonal for distinct labels at vertex i. Require that the sum of its label vectors is the same unit vector s at every vertex. Thus Σ_a ||v_(i,a)||²=1. Each directed edge i→j has a permutation π_ij of labels (reverse edge uses inverse). Define edge discrepancy

    d_ij=1−Σ_a <v_(i,a),v_(j,π_ij(a))>
        = (1/2) Σ_a ||v_(i,a)−v_(j,π_ij(a))||².

This is a positive-semidefinite relaxation with orthogonal fibers, not the stronger relaxation requiring all pairwise cross-label inner products nonnegative.

A zero-cost assignment exists iff the actual permutation constraint system is satisfiable. On every edge, zero cost forces named vectors to agree under its permutation. Transport along a spanning tree and each closed return. If a return σ moves label a at the root, then root vectors v_a and v_σ(a) are equal yet orthogonal, hence zero. Therefore nonzero root mass lies only on actual common fixed labels of the return group. Since their squares sum to 1, at least one such label exists. Conversely choose a true root label and its transported labels, assigning s to them and 0 elsewhere. This proves the claim on each connected component.

Consequently the triangle with holonomy (01)(234) can have an integral signed marginal of mass one, as in the peer result, but NEVER a zero-discrepancy Gram witness. Positivity couples the signed coordinates by a full squared norm.

## Exact cycle discrepancy at every length

For a simple cycle of length L≥3 whose return permutation has orbit sizes m_1,...,m_r, define A_L(m) by

    odd m:  sin(π/L)/(m sin(π/(Lm))),
    even m: sin(π/L)/(m tan(π/(Lm))).

The minimum TOTAL discrepancy over the L edges in the stated Gram relaxation is exactly

    L (1−max_i A_L(m_i)).

Here m=1 has A_L(1)=1. In the false case, actual discrete assignments always need precisely one broken edge (choose any assignment along the first L−1 edges). The positive relaxation can smear this defect, but its cost is strictly positive.

### Proof

Gauge all but one edge to the identity. The lifted directed cycle of labels decomposes into cycles of length Lm, one per return orbit. The index j mod L identifies the base vertex; thus fiber entries j and j+rL are orthogonal for distinct r mod m.

Average the Gram matrix over the cyclic shift of all lifted cycles simultaneously (the shift is a global permutation of vertex/label coordinates preserving constraints and objective). In each orbit the Gram block is circulant, with entries f(d) and nonnegative Fourier weights μ_k, k mod Lm:

    f(d)=Σ_k μ_k exp(2πikd/(Lm)).

Let w be the total squared norm carried by the orbit at each vertex. Then f(0)=w/m and f(jL)=0 for j=1,...,m−1. Discrete Fourier inversion on residues modulo m yields exactly

    Σ_{k≡r mod m} μ_k = w/m² for each r mod m.

This argument needs only PSD of each principal Gram block; correlations across different orbits cannot improve the bound. The contribution to the edge-score sum is Lm f(1), so maximize real part of the Fourier coefficient separately in each residue. The maximal cosine comes from the unique smallest absolute representative of r mod m, or the two tied representatives at r=m/2. For r=0 take frequency0. Hence the optimal edge-score contribution is

    (Lw/m) Σ_{r=0}^{m−1} cos(2π min(r,m−r)/(Lm)).

The cosine sum is the Dirichlet kernel (odd m) or the average of the two tied endpoints (even m), giving m A_L(m). The orbit weights sum to one, so the maximum total score is at most L max A_L(m).

For equality choose a maximizing orbit and zero all others. Set μ mass 1/m² on the selected minimal representative in each residue, splitting it symmetrically at the even tie. This is a real PSD Gram matrix; same-fiber orthogonality is exactly the residue inversion above. The sum of vectors in each fiber is identical: summing over jL cancels every nonzero residue mod m, and the only surviving frequency is 0. Its norm is m²μ_0=1. This is therefore a feasible witness with the asserted optimal value. It can contain negative cross-label inner products, so the formula is NOT advertised for the entrywise-nonnegative strengthened SDP.

### Which orbit wins?

For fixed L, set θ=π/L. Odd m gives sinc(θ)/sinc(θ/m), decreasing in m; even m gives sinc(θ)·(θ/m)cot(θ/m), increasing in m. Here sinc(x)=sin(x)/x, decreasing for 0<x≤π/3, and x cot x decreases there. Every odd value is above sinc(θ), every even value below it. Thus a smallest odd orbit wins whenever any odd orbit exists; otherwise the largest even orbit wins. In an inconsistent system all m≥2, so the universal sharp minimum over all return permutations is the m=3 cost

    (2L/3)(1−cos(2π/(3L))).

At L=3 it is 2(1−cos(2π/9))≈0.467911; the m2 orbit instead costs 0.75. The signed gcd example (2,3) reaches the m3 bound. As L→∞ the sharp Gram cost is (4π²/27)/L+O(L^(-3)). Thus even exact zero detection does not itself give a uniform positive gap on arbitrarily long cycles.

## A quantified return-cover bound for arbitrary graphs

Let C be any closed directed walk based at a root, length L_C, with transported permutation σ_C. Regard all label vectors as one direct-sum vector; telescoping transported differences and Cauchy-Schwarz give

    Σ_{a moved by σ_C} ||v_(root,a)||²
      = (1/2)Σ_a ||v_a−v_σ_C(a)||²
      ≤ L_C Σ_{e traversed by C} d_e,

where each traversal counts with multiplicity. Suppose a finite collection of return walks covers every root label by its moved set. Pick nonnegative weights w_C such that Σ_(C moving a)w_C≥1 for every label. With

    K = max_e Σ_C w_C L_C multiplicity_C(e),

summing the inequalities proves total discrepancy ≥1/K. Minimize K by finite linear programming over those return walks to obtain the strongest bound of this form. The cover hypothesis is equivalent to no common fixed label when all fundamental returns are included (a tree transports any other return as their composition). This bounds actual named phase losses rather than simply separately minimizing local edge costs.

## Numerical replay

Evaluated the constructive kernel f(d)=(1/m²)Σ_r cos(2π k_r d/(Lm)) for L=3..20 and m=1..12 (ties symmetrized by cosine). All 3,672 checks of same-fiber orthogonality and common-sum norm passed within 2e−15 or roundoff of sums; the maximum absolute orthogonality residual was 1.85e−16. The exact proof is the Fourier residue identity, not numerical tolerance.

## Archive roots and scope

- [THM-1405 star quotient](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/01-canon/theorems/THM-1405-star-quotient-is-the-cycle-space-transverse-to-isomorphism.md): a cycle coordinate is intrinsic only after mounting its named return; here the permutation orbit lengths control the exact positive relaxation.
- [Nine-clock three-image score frame](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/research/nine-clock-three-image-score-frame.md): the m3 orbit is the actual cheapest false holonomy under this Gram objective, not a guessed scalar three-symbol summary.
- [Bounded pentagon correlation frontier](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/research/weil-crypto124-bounded-pentagon-correlation-frontier.md): its cosine boundary similarly separates unrestricted PSD from bounded physical latent marks. The present result specifically admits signed cross-label overlaps.

Compare the [positive equi-isoclinic frame metric](https://github.com/eliottcassidy2000/math/commit/01122b48b592b52b68b50e332578d14e331375c4). Positive norm coherence here detects true fixed-point consistency, but the norm relaxation has a shrinking gap and is not a global arithmetic height theorem. For Erdős #151 the remaining issue is whether a physical branch has exactly bijective interfaces; this result does not license replacing its general selector relations by permutations.
