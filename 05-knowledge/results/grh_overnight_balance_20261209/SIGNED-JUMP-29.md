# Signed jump covariance certifies the cubic Weil form through log 29

**Proved without GRH.** For \(A=\zeta_{\mathbf Q(\sqrt[3]2)}/\zeta\), 
\[
 Q_A(f)\ge 10^{-3}\|f\|_2^2\qquad
   (\operatorname{diam}\operatorname{supp}f\le\log29).
\]
This improves the [two-clock log-19 certificate](GAMMA-TAIL-19.md), includes both signs of Euler rows, and does not require any simultaneous exact mesh for prime logarithms. The [integer interval replay](SIGNED-JUMP-29.js) verifies 220 pivots. As in the previous apertures, this checks the full supported test space, not just these 220 step functions. It is not a proof of GRH for the cubic factor.

## 1. Arithmetic inputs and full block estimate

At \(L=\log29\), the active rows, as terms of the symmetric shift operator \(T\), are
\[
 +\frac{\log7}{\sqrt7}T_{\log7}+\frac{\log13}{\sqrt{13}}T_{\log13}
 +\frac{\log19}{\sqrt{19}}T_{\log19}
 -\frac{2\log5}{5}T_{\log25}.
\]
The three inert-in-the-cubic (3-cycle) rows have trace \(-1\); the square of the transposition at 5 has trace \(2\). The replay derives these from counts of roots of \(x^3=2\bmod p\) and omits totally ramified 2 and 3. Each shift exceeds \(L/2\), so each symmetric zero-extended unit shift has norm \(1/2\); let \(S\) be the sum of half the absolute four weights. The absolute majorant is only used on the unresolved high block, not on the finite signed block.

As in [GAMMA-TAIL-19](GAMMA-TAIL-19.md), the \(M\)-rate gamma truncation gives \(Q_M=D_MI+T-K_M\preceq Q_A\), with 
\[
 K_M(x,y)=\tfrac12\sum_{j=0}^{M-1}e^{-(j+1/2)|x-y|}.
\]
Let \(P\) project to normalized constants on equal cells of length \(h=L/n\). Let \(M'\le M\), \(B=PT(I-P)TP\), and \(\mu'=\frac{h^2(M')^2}{2\pi^2}\). The primitive bound on \(P^\perp\), together with the monotonicity of each archimedean rate contribution, implies that the high diagonal block of \(Q_M\) is at least \((D_{M'}-S-\mu')I\).

**Gamma mixed derivative is uniformly bounded.** On the full line the Fourier multiplier of \(K_M\) is \(\sum_{j<M}(j+1/2)/((j+1/2)^2+\tau^2)\). Its derivative operator therefore has norm at most \(\pi/2\), since \(\sum_{j\ge0}|\tau|/((j+1/2)^2+\tau^2)=(\pi/2)\tanh(\pi|\tau|)\). For example, the last sum follows by logarithmically differentiating the product for \(\cosh(\pi\tau)\). Restrict back to the interval and use the cell Neumann Poincaré inequality \(\|(I-P)v\|_2\le h\|v'\|_2/\pi\). This shows \(\|(I-P)K_M P\|\le h/2\), independently of the rate count. Use squared Cauchy with parameter \(\eta>0\):
\[
 \|(I-P)(T-K_M)P p\|^2
 \le (1+\eta)\langle Bp,p\rangle +(1+\eta^{-1})h^2\|p\|^2/4 .
\]
Absorb the actual cross term with a parameter \(\beta>0\). It suffices to verify a finite matrix and a scalar:
\[
 \begin{split}
 P[(D_M-r-\omega_K)I+T-K_M]P-\tfrac{1+\eta}{\beta}B&\succeq0,\\
 D_{M'}-S-\mu'-\beta &\ge r,\qquad
 \omega_K=(1+\eta^{-1})h^2/(4\beta).
 \end{split}
\]
The two truncation counts are intentionally decoupled. The low matrix can retain hundreds of gamma rates while the high diagonal uses the best smaller primitive bound, and the mixed gamma cost does not grow with either count.

## 2. Exact within-cell covariance (not a discretized shift)

On target cell \(i\), write \(x=(i+\theta)h\), \(0\le\theta<1\). Each directed shift by \(u\) reads two adjacent source cell values: if \(u/h=k+\alpha\), its breakpoint is \(t=1-\alpha\). Let \(v\) be the signed row \((-1,+1)\) on source cells \(i+k,i+k+1\), dropping out-of-window indices (zero extension). The mean part uses coefficients \(t,1-t\) in the cell basis; its centered part is
\[
 v\left(\mathbf1_{\theta\ge t}-(1-t)\right).
\]
Use each directed shift with half the Euler coefficient and keep its original sign, using the floor convention also for negative shifts. The exact contribution of an ordered pair of shift jump rows in the same target cell to \(B\) is the outer product of the signed rows multiplied by
\[
 \int_0^1
 [\mathbf1_{\theta\ge s}-(1-s)]
 [\mathbf1_{\theta\ge t}-(1-t)]\,d\theta
   =\min(s,t)-st.
\]
Normalization by \(\sqrt h\) cancels the cell integral \(h\). This is the Gram kernel of the centered cuts (the Brownian bridge covariance). It retains both sign and relative phase. Rounding a shift in \(L^2\)-operator norm would be invalid; the calculation uses the actual two subintervals in every cell. With \(J\) directed shifts, each cell contributes \(O(J^2)\) constant-size row pairs. Thus, unlike iterating the [guarded resolvent](SIGNED-RESOLVENT.md), it does not require generating words of unbounded length. This is the mixed correction missing from approaches that only check \(PTP\) on grid points.

## 3. Replay and completeness

Use \(n=220,\ M=512,\ M'=110,\ \eta=1/4,\ \beta=31/10,\ r=1/1000\). The high scalar lower endpoint exceeds \(0.563\) and the least interval LDL pivot lower endpoint exceeds \(3.25\), with normalized cell indicators. Set \(\mu'\le h^2(M')^2/18\), using \(\pi>3\). The replay checks \(\pi<355/113\) by Machin's formula and bounds \(\gamma<0.5772162\): for \(k\ge n_0\),
\[
 \log(1+1/k)-1/(k+1)=\int_k^{k+1}\frac{k+1-t}{t(k+1)}\,dt
 \ \ge\frac1{2(k+1)^2},
\]
so \(\gamma\le H_{n_0}-\log n_0-1/(2(n_0+1))\), with \(n_0=1000\). The log/exp, square roots, mesh positions, products, and all pivots use scaled-integer enclosing intervals. The low matrix is assembled using exactly integrated exponential kernels. This replaces the previous \(n=230\) certificate, treating two more clocks with fewer cells.

The new method is also a semidecision for any **strictly** positive fixed aperture, with the same convergence of lowest gamma truncations proved in [SIGNED-RESOLVENT](SIGNED-RESOLVENT.md). If its true infimum exceeds \(r\), take a fixed \(M=M'\) large enough that the truncated infimum has a strict gap, and \(D_M\) large enough to choose \(\beta\) with \((1+\eta)\|T\|^2/\beta\) smaller than that gap. Then take the mesh fine enough that both \(\mu'\) and \(\omega_K\) are small. Since \(\|B\|\le\|T\|^2\), the finite matrix then passes. No simultaneous rational relation between the shifts is required. The same argument works with a separate \(M'\) if a useful explicit bound is available. For exact integer replays, if a breakpoint is exactly a cell edge it can be resolved by checking equality of powers of the aperture base and the shift multiplier, rather than requiring a strict interval bracket as the log-29 script does.

**Remaining gap.** Completeness for each positive finite aperture does not give positivity as \(L\) tends to infinity. The [gap-budget note](GAP-BUDGET.md) shows that under target GRH the *best possible* margin already decays at least exponentially with aperture. A global proof cannot be obtained by extrapolating these finite pivot margins or keeping a fixed absolute error; it needs an arithmetic estimate that tracks directions near the null space or a different structural inequality.

## Further aperture in the same pass: \(\log30\)

The prime set is unchanged through \(\log30\) (29 is a first power of a transposition, so its trace vanishes). The [200-cell replay](SIGNED-JUMP-30.js) with \(M=760,\ M'=100,\ \eta=13/100,\ \beta=33/10\) certifies exactly the same \(10^{-3}\) margin for every support of diameter at most \(\log30\). Its least outward LDL pivot lower endpoint exceeds \(1.0729\) and its high diagonal lower endpoint after cross absorption exceeds \(0.2646\). This supersedes the headline \(\log29\) bound. The next entering nonzero row is the split prime 31, whose negative shift coefficient \(-2\log31/\sqrt{31}\) is almost twice those at 7, 13, and 19. Modest searches with the same parameter shape did not pass \(\log31\), even before the \(31\)-row enters; this is not a negative form witness.
