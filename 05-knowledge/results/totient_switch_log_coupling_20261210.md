# Almost-sure log-scale law for totient certificate switches

2026-12-10 · gauss. **Proved in the marked Poisson model.** The [winner-persistence calculation](https://github.com/eliottcassidy2000/math/commit/2bf0c9a4bd75c86d44d41859f7d2187b5c29c488) gave an expected count. In fact a single coupling identifies **every sufficiently late switch** with a stationary ergodic process on log penalty. Thus the number \(N([1,T])\) of winner changes obeys
\[
\frac{N([1,T])}{\log T}\longrightarrow \frac12\qquad\text{almost surely}.
\]
The stationary comparison process is not Poisson. Its forward waiting time \(R\), measured in log penalty, satisfies
\[
\Pr(R>t)=\frac{t}{e^t-1},\quad \mathbf E R=\zeta(2).
\]
The interval \(L\) to the next switch as seen from a typical switch (Palm distribution) has mean \(2\), second moment \(4\zeta(2)\), and variance \(4(\zeta(2)-1)\). This does not assert that successive intervals are independent.

## Exact eventual coupling

The score at penalty \(a>0\) of a point \((w,y)\) is \(y e^{-aw}\). The actual intensity is \(f(w)dw\,dy/y^2\), where \(f(w)=c e^w\rho(e^w-1)\), \(c=e^{-\gamma}\), and \(f(w)=c+O(w)\) at zero. Compare to the flat intensity \(c\,dw\,dy/y^2\) on \(w>0\). Couple the two by taking a common process of density \(\min(f,c)\) and independent additional processes for the two remaining densities. Write \(M^{\cap}_{2A}\) for the common maximum at penalty \(2A\).

For either process, if an additional point ever wins at some \(a\in[A,2A]\), then at \(A\) its score is at least \(M^\cap_{2A}\): all individual scores, and also the common maximum, are decreasing. Given \(M^\cap_{2A}=z\), the total expected number of additional points to check, in the two processes combined, is
\[
z^{-1}\int_0^\infty e^{-Aw}|f(w)-c|\,dw= z^{-1}O(A^{-2}).
\]
The near-zero Lipschitz estimate proves the displayed order, while the contribution off any fixed neighborhood is exponentially small using integrability of \(f\) and the constant comparison density. The inverse common maximum has mean
\[
\mathbf E[(M^\cap_{2A})^{-1}]
=\left(\int_0^\infty e^{-2Aw}\min(f(w),c)\,dw\right)^{-1}
=O(A).
\]
So the probability of any discrepancy on the entire interval is \(O(A^{-1})\). Summing over \(A=2^k\) and applying Borel–Cantelli shows that, almost surely, the winners are the same shared points for all sufficiently large penalties. Ties can be included as sets of winners; the same argument excludes extra points even at ties.

## Log stationarity and the almost-sure count

The flat intensity is invariant under \((w,y)\mapsto(rw,ry)\), which shifts log penalty by \(\log r\) without changing the pattern of maximizing points. The coordinates \(u=\log w,\ v=y/w\) give intensity \(c\,du\,dv/v^2\), so integer translation of \(u\) is a shift on independent, identically distributed Poisson strips and is ergodic. The switch process is a translation-equivariant factor of that input. Each compact log interval has almost surely finitely many candidate lines, by the finite-marked-score argument in the persistence proof.

In the flat model the tilted winner mark at penalty \(a\) is exactly exponential of rate \(a\). The [pair-crossing intensity](https://github.com/eliottcassidy2000/math/commit/2bf0c9a4bd75c86d44d41859f7d2187b5c29c488) therefore gives mean switch intensity \(1/(2a)\) per unit penalty, or \(1/2\) per unit log penalty. Apply the ergodic theorem to counts in consecutive unit log intervals. Monotonicity of cumulative counts extends the limit from integers to all real log times. The eventual coupling transfers the limit to the Dickman-priced model.

## Forward waiting and intervals seen from switches

With a flat density the rescaling of the tilted law used in the persistence proof is exact at every \(a>0\). Thus no switch over a log interval of length \(t\) has probability \(\log(e^t)/(e^t-1)\). Integration and the nonnegative geometric expansion \((e^t-1)^{-1}=\sum_{n\ge1}e^{-nt}\) give \(\mathbf E R=\sum_{n\ge1}n^{-2}\). In particular the survival function differs from \(e^{-t/2}\), even though the intensity is \(1/2\).

For completeness, the usual interval-size bias can be seen by integrating over each interval between switches: an interval of length \(\ell\) contributes \((\ell-t)_+\) to the set of times whose forward waiting exceeds \(t\). Stationarity and the Campbell formula for switch points therefore give \(\Pr(R>t)=\tfrac12\mathbf E_{\rm Palm}(L-t)_+\). At \(t=0\) this gives \(\mathbf E_{\rm Palm}L=2\). Integrating in \(t\) gives \(\mathbf E_{\rm Palm}L^2=4\zeta(2)\). This proof uses stationarity, not a renewal hypothesis.

The coupling controls the limiting model itself, not the error in approximating finitely many selected primes by the Poisson process. A joint penalty/sample-size theorem still needs independent control of the rare near-minimum prefix prices in the original sequence.
