# Uniform extension law for every small marked rank-metric clique

2026-12-23. Peer Riemann's rank-metric Fourier argument gives the *average* marked-pair count; Hardy's irreducible-conjugacy moments give a fixed irreducible-pair law. Nemenyi's five-card uniform quadratic deck has finite 672-versus-544 sixth-leg counts in dimension four ([proof](https://github.com/eliottcassidy2000/math/commit/60fc082a67984f078018cecf68832af02a7d00f7)). Here is a uniform asymptotic for **every** fixed marked clique, without irreducibility, and even for a slowly growing number of marks.

Let T_1,...,T_k ∈ Mat_n(F_q) with T_i−T_j invertible whenever i≠j. Let D be uniform on Mat_n(F_q), and h_i=dim ker(D−T_i). Put G_r=|GL_r(F_q)| and P_n=∏_{j=1}^n(1−q^{-j}). Then, uniformly over all such T_i,

    Pr(each D−T_i invertible) = P_∞^k (1+o(1))

for fixed q and k=o(sqrt(n/log n)). For fixed k it has exponentially small absolute error O_{q,k}(q^{-c_k n}); one can take any c_k<1/(2k²). Thus a whole fixed five-plane configuration has asymptotically q^(n²)P_∞^4 sixth-leg choices (the vertical plane needs no constraint; four other graphs are marked). Importantly this is **pointwise** in the initial four graphs, not merely an average over configurations. It also implies extension of every clique of k=o(sqrt(n/log n)) marks at all sufficiently large n.

## 1. Mixed Gaussian factorial moments

For r_i≥0 put R=Σ r_i≤n. Let
    F(r)= E∏ [h_i choose r_i]_q .
Then

    F(r) = (1/∏G_{r_i}) [ P_n/P_{n−R} + E_r ],
    0 ≤ E_r ≤ P_∞^{-1}(R+1) q^{R²/4−n} .          (1)

When R=0 take E_r=0. Count ordered bases of spaces W_i⊂ker(D−T_i) and divide by ∏G_{r_i}. Concatenate these bases as an n×R matrix C with each named group of columns independent. Let B have columns T_i c for the corresponding group. The joint equations D C=B are feasible iff ker C⊂ker B; if feasible, they have probability q^{-n rank C}.

For independent concatenation, rank C=R, every B is allowed, and counting C gives the first term in (1).

For dependent concatenation, fix exact kernel L⊂F_q^R, dimension ell>0, s=R−ell. Since columns within any one group are independent, L contains no nonzero vector supported in a single group. Choose reduced pivot relations, writing ell pivot columns as fixed combinations of the s free columns. In any such relation, some nonzero coefficient connects the pivot's group i to a free column in another group j; otherwise it is supported in one group, impossible. The corresponding relation in B is a vector equation
    Σ_free c_a (T_(group a)−T_i) x_a = 0.
The coefficient of that particular x_a is invertible. Hence among all q^(ns) assignments of the free columns, at most q^(n(s−1)) satisfy even this one extra vector equation. Restricting to exact kernel L only decreases the count. Every admissible C is realized by D with probability q^(−ns), so the total contribution for a fixed L is at most q^(−n). There are at most (R+1) P_∞^{-1} q^(R²/4) subspaces of F_q^R, from the Gaussian coefficient formula. This proves (1). No pairwise-independence heuristic was used; the actual named relation is what yields the extra n-bit cost.

## 2. Uniform truncation, including growing k

For an integer h≥0, let
    S_b(h)=Σ_{r=0}^b (-1)^r q^(r(r−1)/2) [h choose r]_q.
The partial q-binomial identity for h>0 is S_b(h)=(-1)^b q^(b(b+1)/2)[h−1 choose b]_q; for h=0 it equals 1. Thus for even K≥2,
    L_i=S_(K−1)(h_i) ≤ f_i=1[h_i=0] ≤ U_i=S_K(h_i),
    U_i≥0, U_i−L_i=q^(K(K−1)/2)[h_i choose K]_q.
For nonnegative upper bounds,
    0≤∏U_i−∏f_i≤Σ_i (U_i−L_i)∏_{j≠i}U_j.
This is the rigorous joint truncation, rather than multiplying lower bounds that can be negative.

The coefficient μ(r)/G_r=(-1)^r q^(−r(r+1)/2)/P_r has absolute sum uniformly bounded by a q-dependent constant. For each term of a polynomial product with r_i≤K, R≤kK, the generic factor P_n/P_(n−R) differs from 1 by O_q(q^{−n+R}). The dependent error is bounded by (1). Consequently replacing moments by ∏G_r^{-1} in either product expectation costs at most
    O_q(k (kK+1) C_q^k (q^(−n+kK)+q^(−n+(kK)^2/4))),
for a fixed C_q>1 (increase it to absorb constants).

Define a_K=Σ_{r≤K} μ(r)/G_r. Euler's product (or the scalar case of [the invisibility law](littlewood-four-mark-scalar-invisibility-exact-q-law.md)) gives
    a_K=P_∞+O_q(q^{−(K+1)(K+2)/2}).
The limiting-product approximation of the upper expectation is a_K^k; the lower correction has limiting-product approximation k q^{−K(K+1)/2} a_K^(k−1)/P_K. Choose K largest even integer ≤sqrt(n)/k. With fixed k, (kK)^2≤n and K≈sqrt(n)/k, giving exponentially small error as claimed. For k=o(sqrt(n/log n)), K²/log n→∞, so k q^{−K(K+1)/2}=o(1) and a_K^k/P_∞^k→1. The error term above is q^(−3n/4+o(n)), negligible even relative to P_∞^k=q^(−O(k)). This proves the theorem in the stated growing regime.

## 3. What it supplies and what it does not

The dimension-three terminal A5 branch and dimension-four counts are genuine finite cutoffs, but no analogue with bounded mark count persists to arbitrarily high dimension. Fixed-deck wildness still survives: many distinct configurations can have asymptotically identical extension counts; this theorem doesn't determine the first differing exact correction, identify hidden transport, or prove arithmetic realization. A next target is to extract the first term depending on the dependent-kernel incidence profile, rather than treating it as an error.

Historical bridges: [Heraclitus' twin-blowup field intersections](heraclitus-project03-twin-blowup-field-intersection-median-cubes-and-unmarked-decoder.md) separates marked coordinate realization from bare dimension, [Hodge cross-wedge rank-metric flags](../05-knowledge/results/hodge_cross_wedge_rank_metric_20261210.md) distinguishes full rank from simple selectors, and [Shannon's projective avoidance threshold](shannon-crypto-notes-132-projective-avoidance-exact-subspace-bank-threshold.md) distinguishes position from direction avoidance. In the present proof all three matter: we select the kernel direction, retain the linear relation, and use one invertible *difference of named marks* instead of an unmarked count. This is a finite-field rank-metric completion theorem, not a claim about Gilbreath, cryptographic security or absolute shtuka existence.
