# MRB all-prime marked phase bank: convergent nonlinear correction and Gaussian tail

## Source route

- Marvin Ray Burns, [The Geometry of the MRB constant](https://marvinrayburns.com/ThegeometryV11.pdf), interprets each n-th root as the edge of the n-cube of volume n and distinguishes the two uncentered alternating limits.
- Burns, [The Analytic Structure of the MRB Constant](https://www.academia.edu/171699324/The_Analytic_Structure_of_the_MRB_Constant_Abel_Plana_Summation_Reciprocal_Residues_and_a_Universal_Greedy_Expansion), derives a branch-jump reciprocal kernel and a rapidly convergent residue approximation. The local residue magnitude and the global contour value remain different predicates.
- Burns, [Every Nontrivial Finite MRB Partial Sum Is Irrational](https://www.journals.latticescipub.com/index.php/ijam/article/view/1307), finite normalized-trace result, and [Structural Barriers to Proving the Irrationality of the MRB Constant](https://www.academia.edu/182996302/Structural_Barriers_to_Proving_the_Irrationality_of_the_MRB_Constant_Finite_support_stabilization_in_bounded_degree_polynomial_trace_descent), finite-support and bounded-complexity trace stabilization. The latter explicitly does not settle the arithmetic limit. The finite paper's public abstract was accessible; the complete PDF was not.
- Burns's [prime-defect announcement](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_prime-signatures-in-the-infinite-mrb-sum-activity-7512306838898421760-3F8p), with archived replay of his single-prime formula in [October MRB/signature audit](https://github.com/eliottcassidy2000/math/blob/e212bd63c231753dc310b7fbd896a52c21588413/05-knowledge/results/signature_axis_cat_map_rr_mrb_20261022.md).
- The newly supplied Christopher D. Long paper, *The sharp Gaussian homogenization constant*, [hexagon:2612.05537v1](https://hexagonmath.org/2612.05537v1): the product of labelled Gaussian overlap transforms versus the power of their average distinguishes cancellation of phase from accumulation of attenuation. We transfer the actual marked phase sum and isolate nonlinear mixing before averaging, rather than applying its TV bound to non-Gaussian radical phases.

Earlier repository sources include [finite-bank prime MRB radical independence](https://github.com/eliottcassidy2000/math/commit/7f1071b4377061829e117ad5dc04e2e09dd2c480) (see commit 7f1071b4377061829e117ad5dc04e2e09dd2c480 for the canonical file), [entire MRB deformation](https://github.com/eliottcassidy2000/math/blob/c51b54ef161e5464fc09247a878da26ca6dfc728/05-knowledge/results/session31_mirror_mrb_20261022/ENTIRE_MRB_DEFORMATION.md), and [Gaussian large-peak coupling in the corrected Haar tangent](https://github.com/eliottcassidy2000/math/blob/7cdd340a3526aa23f4c289f7358dfe86b3046f51/05-knowledge/results/kaczynski_mrb_large_peaks_mod_first_passage_20261211.md). The new theorem concerns explicitly prime-marked twists of the actual defining series, not the independent Haar model.

## 1. Exact convergence criterion for every bounded infinite prime mask

Put g_n=n^(1/n), C=sum (-1)^n(g_n−1). Assign a bounded real phase θ_p to each prime, |θ_p|<=M, and keep the marked prime exponents

    φ_n = (sum_p θ_p v_p(n))/n,
    D_N(θ)=sum_(n<=N)(−1)^n g_n (exp(iφ_n)−1).

For θ_p=4π at a single odd prime p, this is Burns's prime channel (the phase is 4πv_p(n)/n). Arbitrary real phases define analytic throughputs; they need not be algebraic Galois actions.

Since |φ_n|<=M log n/(n log2) and g_n−1=O(log n/n), the following nonlinear residual converges absolutely and uniformly on each bounded bank:

    R(θ)=sum_(n>=1)(−1)^n [g_n(e^(iφ_n)−1)−iφ_n].

Indeed each term is O_M((log n)^2/n²) by |e^(ix)−1−ix|<=x²/2 for real x. The same convergence on bounded complex phase banks follows with a bounded exponential factor. Thus the only potentially divergent term is the linear marked prime sum.

For odd primes p, the p-adic valuation decomposition gives

    L_(p,N)=sum_(n<=N)(−1)^n v_p(n)/n
           =sum_(k>=1,p^k<=N) p^-k sum_(j<=N/p^k)(−1)^j/j.
    L_p=lim_N L_(p,N)=−log2/(p−1).

Every truncated inner alternating harmonic sum differs from −log2 by at most 1/(floor(N/p^k)+1). Therefore for each odd p<=N the error from existing powers is at most log_p(N)/N, and from missing powers at most 2/N. Summed over primes these are O(π(N)/N+log(N)/sqrt(N)), using the count of prime powers of exponent>=2. In particular the error tends uniformly to zero after multiplication by bounded θ_p; e.g. the standard elementary bound π(N)=O(N/log N) suffices.

For p=2, all terms affected by the valuation have even index, and no alternating cancellation:

    L_(2,N)=sum_(k>=1,2^k<=N) 2^-k H_floor(N/2^k)
           = log N + γ − 2 log2 + O(log N/N).

Use the ordinary harmonic expansion and sum the two geometric moments. Consequently

    D_N(θ)= i θ_2 (log N+γ−2log2)
             − i log2 sum_(3<=p<=N) θ_p/(p−1) + R(θ)+o(1),

uniformly on bounded banks. This isolates the full parity obstruction: the dyadic channel has logarithmic drift, whereas all odd channels together have at most log-logarithmic drift. Hence D_N converges exactly when θ_2=0 and the ordered odd-prime reciprocal sum converges. In particular rotating all odd primes by 4π has a logarithmic-logarithmic imaginary divergence, rather than a finite aggregate of the individual nonzero defects. Subtracting the explicit linear term gives a well-defined continuous nonlinear comparison for *all* bounded phase banks. Continuity in the product topology on a bounded bank follows from uniform absolute summability.

## 2. All-orders mixed comparison is absolutely summable

For distinct primes p_1,...,p_r, r>=2, differentiate the uniformly convergent residual. With real phases, the mixed derivative has absolute value bounded by

    e^(1/e) sum_(n>=1) product_i v_(p_i)(n) / n^r
      = e^(1/e) ζ(r) product_i 1/(p_i^r−1).

Expand each valuation as a sum of divisibility indicators, interchange positive sums, and use pairwise coprimality. Thus the exact mixed r-prime interaction has a uniform tensor-product bound. In particular the contribution of two marked primes to the mixed correction is O(1/(p²q²)), even when every other phase is arbitrary within the bank. Individual first derivatives of R are O_M(log p/p²): differentiate once and bound |g_n e^(iφ_n)−1| by O_M(log n/n), then sum over p^k multiples. This shows removal of all phase marks above P changes R by O_M(sum_(p>P) log p/p²), at worst O_M(log P/P) using the sum over all integers.

There is a second exact formulation without differentiation: expand e^(iφ_n)=product_(p|n) [1+(e^(iθ_p v_p(n)/n)−1)]. The sum over all subsets of size at least two is absolutely summable over n, uniformly in the mask, because its absolute value is bounded by exp(L_n)−1−L_n, L_n<=M log n/(n log2). This is the many-prime generalization of a pairwise phase comparison: the singleton terms carry the only nonabsolute part and all genuinely mixed terms are paid in an ordinary convergent series. It does not promote independence of finite-field radical packets to independence of the full analytic sum.

## 3. A Gaussian limit for independent signed prime marks, with the same-frame residual retained

Let θ_2=0 and θ_p=4π ε_p for odd primes, with independent fair signs ε_p. The series sum ε_p/(p−1) converges almost surely and in L² (independent centered variables with summable variances). The marked twist therefore converges almost surely, with exact decomposition

    D(ε)=−4πi log2 sum_(p odd) ε_p/(p−1)+R(4πε).

For its difference from the bank truncated at P, the nonlinear remainder is deterministically O(log P/P). The linear variance scale (ignoring its fixed scalar multiplier) is σ_P²=sum_(p>P)(p−1)^−2 ~ 1/(P log P) by the prime number theorem and partial summation. The maximum normalized summand is O(sqrt(log P/P)), so the independent infinitesimal triangular-array central limit theorem applies. The nonlinear remainder divided by σ_P tends to zero, since log P/P divided by σ_P is O(log^(3/2)P/sqrt(P)). Hence

    (D(ε)−D(ε_{<=P}))/(-4πi log2 σ_P) -> N(0,1)

in distribution, and the imaginary/real components are interpreted in the complex plane (the limiting Gaussian is on one real line after normalization). This is a limit of the *difference between two same-frame signed prime banks*, not of the unperturbed MRB value. No total variation conclusion is claimed. If the finite coherent Kummer actions of Burns are used for signs ±1, every finite bank corresponds to their composition; categorical continuity at an infinite limit remains an additional arithmetic premise.

The Gaussian paper's homogenization lesson is directly visible here: averaging the labels/signs first kills the linear mean while preserving variance and the second-order mixed budget. Neither the finite irrationality theorem nor the existence of many distinct phase limits rules out a rational value of the untwisted C, because a Galois action on the radical field need not be continuous for real limits. That is precisely the remaining arithmetic bridge.
