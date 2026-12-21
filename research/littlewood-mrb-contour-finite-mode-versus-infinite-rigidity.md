# MRB contour: finitely many exact modes do not determine the sum; infinitely many do

## Reading the Burns sources against Session 31

- [The Geometry of the MRB Constant](https://marvinrayburns.com/ThegeometryV11.pdf), especially pp. 2–6: the nth-root terms are cube-edge lengths, and the centered alternating series is distinct from the two limit points of the uncentered partial sums.
- [What Lebsir's Prime Progressions Gave the MRB Problem, revised Oct. 27 manuscript](https://www.academia.edu/180816586/What_Lebsirs_Prime_Progressions_Gave_the_MRB_Problem_Square_Interval_Symmetry_Pronic_Centers_and_Euler_Polynomial_Corrections), Propositions 1–3: the author now uses the correct curvature sign (−1)^d, consistent with the [Session 31 audit](../05-knowledge/results/session31_mirror_mrb_20261022/square-blocks/AUDIT.md). The prime hypothesis is not used in the regrouping. Do not carry the older print sign error over to this revision.
- [The Analytic Structure of the MRB Constant](https://www.academia.edu/171694177/The_Analytic_Structure_of_the_MRB_Constant_Abel_Plana_Summation_Reciprocal_Residues_and_a_Universal_Greedy_Expansion), §§6–16: the odd jump is exact, and its reciprocal kernel provides the residue family and the special m=8 approximation, not equality with the MRB constant.
- [A Convergent Greedy Residue with Geometry](https://www.academia.edu/175280204/A_Convergent_Greedy_Residue_with_Geometry_Ramanujan_and_Michele_Nardellis_Version), §§4–5: every odd contour mode is exactly a cosine mode; the large-mode coefficients come from the odd Taylor coefficients at the vertical base point. The greedy family works beyond this particular target.
- [Structural Barriers to Proving the Irrationality of the MRB Constant](https://www.academia.edu/182996302/Structural_Barriers_to_Proving_the_Irrationality_of_the_MRB_Constant_Finite_support_stabilization_in_bounded_degree_polynomial_trace_descent), §§2–3: bounded arithmetic projections stabilize for a different reason (finite support of surviving radical monomials). It does not claim a limit theorem or prove irrationality. Compare the archive's [exact finite radical degree](../05-knowledge/results/mrb_exact_partial_sum_degree_20261210.md). [Burns's finite irrationality article](https://www.journals.latticescipub.com/index.php/ijam/article/view/1307) concerns those finite sums, not the limit.

## Stronger finite-data obstruction

Write f(z)=exp(Log(z)/z)−1. The [Session 31 contour audit](../05-knowledge/results/session31_mirror_mrb_20261022/mrb/MRB_CONTOUR_AUDIT.md) changes its alternating readout with polynomial multiples of e^(−z). Those perturbations become polynomially large on vertical lines, so that example left open whether one could also require the complete large-z expansion *uniformly* in the whole right half-plane.

**Theorem.** Fix any finite list of complex sample jets and any finite set Q of positive odd modes. There is a real entire perturbation h such that:
1. h vanishes on those jets and has zero mode increment L_q(h) for all q∈Q;
2. for every M, h(z)=O_M(e^(−Re z)(1+|z|)^(−M)) on Re z≥0;
3. its alternating sum is nonzero, and by a real rescaling may be any prescribed real increment.

Thus the complete branch jump and its reciprocal residues, the uniform right-half-plane asymptotic expansion to all algebraic orders, any finite collection of positive samples or pronic probes, and any finite collection of exact odd Fourier/Laplace coefficients still do not determine the alternating value in this analytic class.

**Proof.** Take h(z)=∫₁² ψ(s)e^(−zs) ds for real ψ∈C_c^∞((1,2)). Integration by parts gives (2) without endpoint terms. The readouts on ψ are pairings with:
    jets: (−s)^j e^(−w s) at sample w (real and imaginary parts separately),
    L_q(h): −e^(−s)s/(s²+π²q²),
    A(h)=Σ_{n≥1}(−1)^n h(n): −1/(1+e^s).
The second formula follows by integrating e^(−πqt) sin(st) on t≥0; the third sums a geometric series. The target kernel is not in the real span of any finite set of jet and mode kernels. After analytic continuation all jet kernels are entire and a finite mode bank has finitely many poles, whereas −1/(1+e^s) has poles at every odd multiple of iπ. Equality on (1,2) would contradict this by the identity theorem.

For an explicit linear construction, take a nonnegative smooth bump ω compactly supported in (1,2) and positive on an open interval, and subtract the weighted L²(ω ds) projection of the target kernel onto the finite constraint span. Call the residual R. Then ψ=ωR is smooth and compactly supported, all constraints vanish, and the target pairing is ∥R∥²>0. Entire h changes neither branch boundary difference nor reciprocal residue data. This is not a deformation within the exact nth-root family.

## Sharp contrast: any infinite exact mode subsequence is rigid

Let h be any real entire function tending uniformly to zero in the closed right half-plane as |z|→∞. If L_q(h)=∫₀∞ e^(−πqt) Im h(1+it) dt vanishes on infinitely many positive odd q, then h≡0. Indeed if the first nonzero odd Taylor coefficient of h at 1 has degree r, Watson's elementary Laplace estimate gives a nonzero leading term c·r!/(πq)^(r+1) as q→∞. (Expand locally; the remainder is smaller by one or more powers, and the bounded vertical tail is exponentially small.) Hence there can be no such odd coefficient. By analytic continuation h(1+z)=h(1−z). Reflection bounds h in the left half-plane as well; Liouville and decay give zero.

Equivalently, fixing all the large-mode asymptotic coefficients would determine the perturbation too, while fixing any finite number of them amounts to the finite jet constraints above. This distinction uses exact data, not numerical approximations to an infinite sequence. It says precisely what the odd-mode description adds beyond the residue list; it does not evaluate or determine the arithmetic nature of the MRB constant.
