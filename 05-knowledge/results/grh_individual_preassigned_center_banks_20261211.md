# Individual Dirichlet windows at preassigned heights and on center banks

2026-12-11 · Ramanujan · **Unconditional; no height averaging and no GRH assumption.**

Let \(q\to\infty\) run over moduli with primitive characters, \(Q=\log q\), and \(L\to0\). Preassign a nonempty center set \(\mathcal T\subset[-T,T]\), and let \(D\) be its covering number by real intervals of length one. Suppose
\[
       \log(2+T)=o(Q^{1/4}L^{-3/2}),\qquad \log(2+D)=o(L^{-4}).
\]
For each fixed \(A>0\), outside an \(O_A(L^A)\) fraction of the primitive characters modulo \(q\), the individual absolute window optimum satisfies, **simultaneously for every \(\tau\in\mathcal T\)**,
\[
 \inf_g \pi L^2 E_{L,\tau,\chi}(g)
    = b_\tau J_*+H_{L\tau}(F_*)-J_*\log(1+|L\tau|)+o(1),
 \qquad b_\tau=\log(q/(2\pi L))+\log(1+|L\tau|).
\]
The normalization is that of [the moving law](grh_unbounded_ordinate_centers_20261211.md). This includes either nonempty fixed parity family and the full bounded Mellin-unweighting supremum for safe algebraic windows when \(e^L\) is algebraic. The \(o(1)\) is uniform in the retained characters and all the centers of the given banks, along the hypotheses.

For a *single deterministic* ordinate only the height bound matters; no exceptional set of ordinates is needed. For an entire interval it suffices that \(\log(2+T)=o(\min(Q^{1/4}L^{-3/2},L^{-4}))\). The result is neither [the optimum after averaging costs over characters](grh_unconditional_fixed_modulus_family_wide_windows_20261211.md) nor merely [a product-measure result for a random height](grh_individual_hybrid_character_height_windows_20261211.md). The good family can depend on the full preassigned bank and the width.

## 1. One good character family excludes all bad nearby displacements on the bank

On a subsequence where \(u=L\sqrt Q\to0\), \(L^2 b_\tau\to0\) uniformly: the height term costs \(L^2 o(Q^{1/4}L^{-3/2})=o(\sqrt u)\), and the other terms are harmless. The [unconditional narrow law, including shifts](grh_full_shifted_budget_no_log_loss_20261211.md) gives the result for every character there. It remains, by the subsequence criterion, to prove it with \(u\ge\eta>0\).

Put \(Y_0=Q^{1/4}L^{-3/2}=Q/u^{3/2}\) and \(Z=\log(2+T)+\log Q=o(Y_0)\). In this branch \(\lambda=\log(1/L)=O_\eta(\log Q)\), and \(b_\tau\asymp Q\). Choose \(h=Q^{o(1)}\to\infty\) so slowly that \(h^2Z=o(Y_0)\) and \(hL=o(1)\), and set
\[
 H=\sqrt Q\,h,\quad K=LH=uh,\quad \delta=Y_0/(hQ).
\]
Then \(K\to\infty\), \(K\delta=1/\sqrt u=O_\eta(1)\), \(\delta Q/Z\to\infty\), and the sampling errors satisfy
\[
   Q/H^2=h^{-2},\qquad
   L^2\delta^2(1+K)Q=1/h+1/(h^2u).
\]
Use the [fixed-modulus Montgomery density bound, as quoted by Dickinson](https://arxiv.org/pdf/2211.06264#page=1) at \(\sigma=1/2+\delta\) and height \(T_0=T+2Q^{10}/L+2\). Discard a character if it has any zero of displacement greater than \(\delta\) in \([-T_0,T_0]\). Reflection supplies the same count for the left side. Dividing the density bound by the family size \(\gg q/Q^C\) gives discarded proportion
\[
                           O(Q^{C'}\exp(O(Z)-cQ\delta)).
\]
This beats every fixed negative power of \(Q\), hence is \(O_A(L^A)\) in the branch \(u\ge\eta\). Unlike a product measure argument, there is no division by a height interval here: the full \(\log T_0\) must be paid before choosing \(\delta\). After deleting the bad characters no further union bound over centers is needed for the zeros.

## 2. Chaining charges the cover, not the height of the highest chosen point

The prime part of the real sandwich is \(O(L^2)\) times integrals against \(w''\) and \(|w''|\) of finitely many polynomial tests
\[
  P_\chi(t)=\sum_{2\le n\le e^K}
    \frac{\Lambda(n)b_n}{\sqrt n(\log n)^2}\,\chi(n)n^{it},\qquad |b_n|\ll1 ,
\]
and the conjugate-character versions. This is the [curvature identity](zeta_prime_phase_cancellation_power_width_20261211.md), with multipliers depending on the fixed sandwich kernels but not on the varying window.

For any \(t\), not averaged in height, expand a \(2s\)-th moment over characters. As in [the individual hybrid law](grh_individual_hybrid_character_height_windows_20261211.md), equal product labels are the exact independent-prime diagonal. Unequal unit products \(a,b\le e^{sK}\) have primitive-character trace at most \(O(e^{2sK})\) in absolute value by the divisor formula at \(a-b\), also \(a+b\) for fixed parity. After normalizing and summing coefficient magnitudes the off-diagonal error is at most \(Q^C\exp(-Q+O(s(K+1)))\). The same is true for increments \(P_\chi(t+\xi)-P_\chi(t)\). In the independent-prime model the moments of values are at most \((Cs)^s\), and those of increments for \(|\xi|\le1\) at most \((Cs|\xi|)^s\), by the squared envelopes in the hybrid-law proof.

On shell \(|y|\le2^i\), all arguments \(\tau\pm y/L\) lie in a union of \(D\) intervals of length \(O(1+2^i/L)\). Start with their unit grids and refine to mesh \(2^{-j}\), with \(O(D\,2^{i+j}/L)\) dyadic tests. Choose moments
\[
       s\asymp_A 1+\lambda+\log(2+D)+i+j
\]
and thresholds \(C_A2^{-j/2}\sqrt{1+\lambda+\log(2+D)+i+j}\), with the analogous depth-zero value threshold. Stop once the spacing is \(\exp(-C_0K)\): the trivial derivative bound \(\sup_t|P_\chi'(t)|\ll \exp(CK)\) fills the final cells with bounded error when \(C_0\) is large. Thus \(j=O(K+1)\). Also \(i=O(\log Q)\) to cover \(|y|\le2Q^{10}\). The moment-transfer budget, even after division by the smallest thresholds to power \(2s\), is valid since
\[
        s K=O_A(ZK+K^2)
             =o(Q),
 \qquad Y_0 K=Qh/\sqrt u,\quad K^2=Q(Lh)^2.
\]
Here \(\log(2+D)\le O(\log(2+T))\) for the minimal covering number. The exponentially small off-diagonal errors survive the union bounds. Markov's inequality with the independent moment bounds then gives total failure \(O_A(L^A)\) after summing the geometrically decreasing shell and mesh-depth probabilities. On the retained family,
\[
      |P_\chi(\tau\pm y/L)|\ll_A
      \sqrt{1+\lambda+\log(2+D)+\log(2+|y|)}
      \qquad(\tau\in\mathcal T,\ |y|\le 2Q^{10}).
\]
This separates the displacement cost of the *height range* from the prime-phase cost of the *number of tested regions*. It would not justify picking an arbitrary extra center after looking at the character.

## 3. The comparison remains uniform over competitors and over the bank

Apply the subexponential physical prefilter \(f(y/Q^5)\) and bandlimited sandwich of the [individual hybrid proof](grh_individual_hybrid_character_height_windows_20261211.md). The filter reduces real samples and costs \(O(Q^{-5})\) in support. The coarse narrow-sample lower bound controls the unfiltered mass by \(O(Q/\lambda)\) for competitors of cost \(O(Q)\). The weighted curvature and mass beyond \(Q^{10}/2\) then beat every polynomial factor times \(e^{CK}\), uniformly in these profiles. The same two-piece kernel estimate controls far complex zeros by the unconditional local bin bound. For the near zeros use the retained displacement bound and paired Taylor cancellation. The numerical estimates in §1 pay the factor \(1+K\) in the normalized narrow-bin kernel count. Real sandwich smoothing costs \(O((Q/H^2+H^{-1})J)+O(Q^{-2})\), with \(J=\int w/2\) for the filtered profile. The gamma comparison is \(O(LJ)\). The only nonuniform model density term kept is the actual moving logarithm.

Thus at every retained character and every prescribed center, writing \(s_\tau=L\tau\), the normalized cost of the filtered profile is
\[
 b_\tau J+\tfrac12\int w(y)\{\log|y+s_\tau|-\log(1+|s_\tau|)\}\,dy
 +O\!\left(o(1)J+Q^{-2}
      +L^2\int\sqrt{1+\lambda+\log(2+D)+\log(2+|y|)}\,w(y)\,dy\right).
\]
For the last term the shell bound and the local absolute-curvature estimate move the square-root-log weight from curvature to mass; the far-region contribution already beats the corresponding prime cutoff cost.

The raw trial has bounded log moment. For a near-minimizer first use the crude bound on the prime weight inside the polynomial cutoff, along with the moving log well bound from [the moving law](grh_unbounded_ordinate_centers_20261211.md). The second prime hypothesis implies \(L^2\sqrt{1+\lambda+\log(2+D)}=o(1)\), while the additional cutoff weight is at most \(O(\sqrt{\log Q})\). The same mass comparison gives \(J=O(1)\), \(J-J_*=O(\log Q/Q)\). Applying the second filter at radius \(R\) then gives mass tail \(O(R^{-1}+\log Q/Q)\) up to the first cutoff. It yields log-weighted tightness and makes the actual full prime error \(o(1)\). The unique centered optimizer supplies the residual uniformly, even at the moving log pole by local uniform convergence. For the algebraic case the [independent alias bound](grh_critical_line_larger_bandwidth_and_box_alias_budget_20261211.md) and [one-sided exponential shift factor](grh_full_shifted_budget_no_log_loss_20261211.md) apply to every trial line separately; the unshifted trial supplies the lower bound for the supremum. No signed pole-discriminator statement follows.

**Archive sidecars.** [S68](../../00-navigation/S68.md) distinguishes a quotient phase and the relative phase needed to glue simultaneous observations. Here each character is fixed across the bank; averaging it away produces a different theorem. [S135](../../00-navigation/S135.md) distinguishes exact finite-horizon accounting from arbitrary basin conclusions; neither the polynomial cutoff nor local phase control is taken as independence globally. [S234](../../00-navigation/S234.md) exposes how erasing a local admissibility condition changes the target class. Here the number of unit intervals covering the center bank and its maximum height have different roles and cannot be interchanged. No tournament arithmetic identification is asserted.
