# Joint anchored-star lattice concentration via a common quadratic-free rectangle
2026-12-25. Extends the [single-pair rectangle LLT](https://github.com/eliottcassidy2000/math/commit/05790b9b0ec5041ab8be9f21a60a5bd2b85b2201) and Littlewood's [joint tied-star limit](https://github.com/eliottcassidy2000/each-problem/commit/3953d593d657f50c085638b2721f6280b455dc94). Fix k≥1, independent of n. Condition on all k marked arcs from one anchor being score-tied after omitting their own arc. We assume a feasible internal marked orientation (or average over feasible ones); the event has probability Θ_k(n^(−k/2)) as in the cited star proof. All probability constants may depend on k.

**Theorem.** For the vector (Y_1,...,Y_k) of exact unscaled quartic brackets of the tied flips,
sup_z P(Y∈z+[−w,w]^k | joint tie) ≤ C_k (1+w)^k n^(−3k/2).
In particular the probability all k full normalized Hamilton flips are neutral is
O_k(n^(−k/2)(log n)^(5k/2)),
using the peer's tie-cancelled high-shell bound. No claim of a sharp joint full-derivative atom or a deterministic statement.

## 1. Common physical rectangle
Write a0_i for anchor sign toward unmarked vertex i, a_s,i for leaf s. Set L^s_i=a_s,i−a0_i. Let P be the pattern a0=−1,a_s=+1 for every s, and M its negative; these have L-vectors +2·1 and −2·1. Let O_0 be pattern all −1, and O_s for 1≤s≤k be all −1 except leaf s positive. Their L-vectors are 0 and 2e_s respectively. Every one of these pattern classes has ≥c_k n vertices with failure exp(−c_kn), because unconditionally they are iid fixed-probability categories, and joint tie costs only polynomially. Internal marked signs are frozen.

For each bracket Y_s=Q_s−A_s U_s−K_s (exact per arc, on its tie; include other leaves among its remaining vertices), any two rectangle P×M edges have zero wedge coefficient 2L_center+L_end1+L_end2 simultaneously for all s. K_s vanishes on these edges. After freezing outside this rectangle, the vector Y is affine in independent signs R_ij for i∈P,j∈M. Its coefficient vector is c_ij=u_i+v_j−4A, where each component has exactly the formula from the single-pair proof, summing over the corresponding remaining vertices. All these c are even, so write Z=(Y−Y0)/2=Σ b_ij R_ij, b_ij=c_ij/2∈Z^k. We only need an upper bound on the discrete concentration of Z; actual supporting sublattice could be smaller than Z^k.

## 2. High frequencies: only finitely many alias points
Conditional on marked signs and all other frozen signs except P–O_s edges, s=0,...,k, each u_i/2 is independent across i and consists of a deterministic vector plus independent fair sums in the directions
w_0=1, w_s=1+e_s.
The direction is exactly (2·1+L_k)/2 for a positive-shore source; the corresponding v_j and A are fixed. These k+1 integer vectors span Z^k integrally since w_s−w_0=e_s. For t∈[−π,π]^k, set
g(t)=max_s dist(t·w_s,(π/2)Z).
The common zero set is the finite grid t∈(π/2)Z^k. Moreover dist(t,(π/2)Z^k)≤C_k g(t), by subtracting w_0 from w_s (using nearest residues).

For any i,j, E exp(2i t·b_ij) is a phase times ∏_s cos(2t·w_s)^|O_s|. Thus
E sin²(t·b_ij)≥c_k min(n g(t)²,1)
uniformly in all fixed shifts. The row averages X_i(t)=|M|^−1 Σ_j sin²(t·b_ij) are independent [0,1] variables, so Hoeffding supplies a lower bound c_k/log n uniformly whenever the distance from the alias grid is at least t0=c_B,k/(sqrt(n log n)). To make this simultaneous in t, use a deterministic n^−4 mesh in the k fixed dimensions, polynomial in n, and Lipschitz constant O_k(n) from the deterministic coefficient bound. Failure is exp(−c_k n/log² n). It follows that the conditional characteristic function of Z, ∏ cos(t·b_ij), has modulus ≤exp(−c_kn²/log n) away from t0 neighborhoods of the finite grid.

## 3. Nondegenerate covariance in every direction
As for one pair, condition temporarily on everything except the P–O_s edges and pair off vertices i,i' of P. For any real unit vector θ, at least one |θ·w_s|≥c_k. Given the other groups, that group's difference θ·(u_i−u_i')/2 is a shifted sum of at least c_kn independent fair signs with coefficient magnitude ≥c_k. Thus for small fixed η_k, its absolute value exceeds η_k√n with probability ≥1/2, uniformly in the shift. Disjoint source pairs use independent signs; Chernoff gives c_kn such separated pairs. Apply to a deterministic n^−2 net of the unit sphere (polynomial size for fixed k); the deterministic O_k(n) bound on coefficients extends separation to all directions, adjusting η_k. For each separated source pair and each column j, one |θ·b_ij| or |θ·b_i'j| ≥c_k√n. Hence simultaneously for every θ,
Σ_(i,j)(θ·b_ij)² ≥ c_k n³,
with exponential failure. Also max||b_ij||≤C_B,k√(n log n) with failure O(n^−B), by Hoeffding on the bounded-coefficient sums and the common tied rows (polynomial conditioning loss allowed).

## 4. Fourier on the actual lattice
For t=t_*+δ with t_*∈(π/2)Z^k, each t_*·b_ij is a multiple of π/2 since b is integral. If ||δ||≤t0 and c_B,k is chosen small, |cos(t_*·b+δ·b)|≤exp(−c(δ·b)²): for even multiples this is the ordinary cosine estimate; for odd multiples the left side is a small sine, even smaller. Using section 3, the entire product is ≤exp(−c_kn³||δ||²), uniformly in all alias neighborhoods. Outside them section 2 gives exponential suppression. Thus the integral of the absolute characteristic function over [−π,π]^k is O_k(n^(−3k/2)). Fourier inversion bounds every joint integer atom by that amount. Counting lattice sites in a fixed-width box gives the claimed interval bound. The exceptional event can be made O(n^−B) for arbitrarily large fixed B, so does not change the estimate.

The actual k derivatives differ from their quartic brackets by the peer's hypercontractively controlled remainder. For each, the exceptional degree six and eight are tie-cancelled exactly; use p=C_k log n so Markov beats the n^(k/2) joint-conditioning penalty. With joint probability 1−O(n^−B), a neutral flip implies |Y_s|≤C_kn log^(5/2)n. Apply the joint box estimate, proving the second assertion. Their non-Gaussian shared variance in the macroscopic limit is consistent with this joint lattice bound: the bound keeps the physical sign patterns, rather than multiplying independent one-arc probabilities.

Archive dictionary: [matrix/tournament named overlap](https://github.com/eliottcassidy2000/math/commit/223a79e08677127a0e9d774a9fa4b520699a5a88), [signed successions](https://github.com/eliottcassidy2000/math/commit/e2b8f2fd09715bbb46f0fc8f9ac76a7cc23f109d), [three-scale conditional observer](https://github.com/eliottcassidy2000/math/commit/de921378893786754370da50a858db6497a649c0). At k=1 the actual coefficient lattice can be made sharper (factor 4, parity), as in the prior local-limit proof. At k growing with n, the 2^(−k−1) physical row pattern density becomes a genuine cost; this theorem does not extend uniformly to that regime.
