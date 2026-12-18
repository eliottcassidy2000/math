# A critical-scale Schur bound for the real-degree Selberg sampling proposal

The two primary sources are not the same paper. [Shaibat, *Real degrees in the Selberg class*](https://hexagonmath.org/2612.03803v1) proposes nonintegral degree using real-dimensional Gaussian eigenspaces, a weighted continuous-plus-atomic space and a prime-coefficient contraction. [Gu, *Counterexamples to Selberg’s orthogonality conjectures*](https://hexagonmath.org/2612.02573v3) uses spherical measures and prime-radius interpolation at integral degrees for a different claim. Neither claim is independently certified here. The comparison below concerns a precise endpoint in Shaibat's operator estimate.

## Conditional endpoint

Let d>3, rho=2/d, and h=1−rho. Assume a uniform lower bound of order X^h/log X for the number of primes in each length-asymptotic-to-X^h cell of the dyadic partition used in Shaibat §3. For instance a uniform bound on every interval of length c X^h at scale X, with a sufficiently small fixed c>0, suffices. Under this hypothesis the strict condition d rho>2 can be replaced by **d rho=2** in Proposition 4. At d=60/13 this is a lower bound at exponent h=17/30, not the theorem with an epsilon in [Guth–Maynard](https://arxiv.org/abs/2405.20552). **Published lower bound.** Baker–Harman–Pintz actually prove a lower count of the expected order at exponent 0.525 = 21/40 ([final page of their paper](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31)), not merely existence of a prime. Taking a fixed sufficiently large cell-length constant at that exponent gives the lower count used here; longer cells are covered by subdivision. Hence the argument applies unconditionally to the **reconstruction step** at d = 80/19 as well as at d = 60/13, as also noted in the [independent endpoint audit](https://github.com/eliottcassidy2000/math/blob/10159366985f35f79cb8d32495ed4263f8d3c1e1/research/heraclitus-selberg-marked-reconstruction-bhp-endpoint-80-over-19.md). This does not verify the rest of the Selberg-class claim.

### Retain the cell's atomic mass in both bounds

Use the notation of §§2–4: input scale Z, output scale X, Y=sqrt M, alpha strictly between 1/(2d) and 1/d, length H comparable to X^h, and v=(XZ/M²)^(1/d). Choose alpha<h/2 as well when using the individual-prime coefficient estimate (at d=60/13 this is automatic). Write ell(X)=1+max(0,log X). The scale transform obeys the two estimates of Lemma 2:
`||u||_2 <= ||b||_2,quad ||u′||_{2,X} <= C (v/X)||b||_2`.
Below, the norm on b is the unweighted continuous norm of the input block.

Shaibat's cell-mass estimate gives `m(I) <= C X^(2 alpha) H / ell(X)^4`. Its large-prime-factor part does not require an asymptotic after division by small q: [Brun–Titchmarsh's short-interval upper bound](https://personal.science.psu.edu/rcv4/personal/Publications/mvmffv.pdf#page=6) gives O((H/q)/log(H/q)) uniformly, and log(H/q) is comparable to log X for q≤2X^delta with fixed delta<h. The small-factor argument in Lemma 3 is unchanged (also take delta<1/4). Thus no extra endpoint prime lower bound after division is needed.

Let Pu be the cellwise uniform prime sample average, assigned identically to the continuous and atomic output. On I one has both
`sup_I |Pu−u| <= sqrt(H)||u′||_{2,I}`
and
`sup_I |Pu−u| <= 2 sup_I |u|`.
Apply the manuscript's local Sobolev inequality, in its general-length form `sup_I |u|² <= H^(-1)||u||²_{2,I}+2||u||_{2,I}||u′||_{2,I}`. Multiply by the **same** mixed cell mass and sum. For the second estimate use Cauchy–Schwarz over cells. This yields
`||Pu−u||_{H,X} <= C X^alpha ell(X)^(-2) min{w,sqrt(1+w)} ||b||_2`,
where `w = H v / X`, up to the absolute comparability constants in H. Crucially the coarse bound uses the cell length, not the unit-to-unit trace: there is no logarithmic loss from discarding the mixed cell mass.

### Schur summation at equality

With rho=2/d, one has `w ≍ (Z/(M² X))^(1/d)`. Passing to the weighted input norm costs `Z^(-alpha) ell(Z)^2`. Consequently the high-output block norm is bounded by

`C M^(-2 alpha) (ell(Z)/ell(X))² · k^(-alpha) min{k^(1/d),sqrt(1+k^(1/d))}`, where `k=Z/(M² X)`.

The last factor decays geometrically as a function of |log_2 k| at both ends, since 1/(2d)<alpha<1/d. For X≥Y the log ratio is at most a constant times `1+log M+|log_2 k|`. On the dyadic X,Z lattice, log_2 k depends only on the difference of the two indices and a fixed shift. Thus **each row sum and each column sum** of block norms is O(M^(-2 alpha)(1+log M)^2). The Schur test bounds the high-output operator by that same quantity; it is not necessary to sum over both indices simultaneously. As in the original, the low-output part and unit trace are controlled separately by the geometric bounds in §4. Neither uses a strict d rho inequality. The complete error operator has norm o(1).

The identification on Gaussian differences still follows from local uniform convergence of each transformed truncation and boundedness of the operator just obtained. In particular the proof does not identify an atomic value with an equivalence class in L². The existing Neumann-series argument then reconstructs the unit reading under the conditional endpoint input.

## Transfer and limit

This isolates a specific dictionary for prime-window work: a cell's **total marked mass** is enough for a Sobolev estimate on its continuous output and its named readings together; critical-scale boundedness is a row-and-column summation question, not a sum over all scale pairs. In a Gilbreath or Hardy–Littlewood application it still requires a separate argument connecting the reconstructed linear output to the true ordered prime-gap folds or higher prime correlations. No transfer to these prime-fold or correlation questions is claimed here.
