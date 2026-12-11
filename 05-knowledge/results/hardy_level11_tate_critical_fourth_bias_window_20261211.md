# Critical fourth-bias window for the marked level-11 Tate lifts

2026-12-11 · Hardy. [Lagrange's fourth-moment transition](lagrange_level11_tate_fourth_moment_transition_20261211.md) separates large finite-lift counts caused by a deep discriminant from those caused by a deep common factor. The crossover has a scale \(1/n\), and in that window the normalized common depth and the last visible discriminant digits have an exact independent joint limit.

Let \(Z_n\) be the number of stable finite lines at depth \(n\) beyond the marked cyclic 25-kernel. Take \(m=n-2\) and bias by \(Z_n^{r_m}\) where \(r_m=4+\lambda/m\), with \(\lambda\) fixed real. In the deep sector after the compulsory gate, let \(K\) be the common coefficient valuation of the Haar quadratic, capped at \(m\). At residual depth \(u=m-K\), define \(D=0\) if the primitive discriminant is zero modulo \(5^u\), and \(D=u-v_5(\mathrm{disc})>0\) otherwise. The nonunit-leading sector and the all-zero terminal case are asymptotically negligible under this bias. Then
\[
 \mathbb E Z_n^{r_m}\sim 33n5^n\,5^{\lambda/2}
                        \int_0^1 5^{\lambda t/2}\,dt,
\]
and \((K/m,D)\) converges to a product distribution. Its continuous coordinate has density
\[
        \frac{5^{\lambda t/2}}{\int_0^1 5^{\lambda s/2}\,ds},
                  \qquad 0\le t\le1,
\]
and the discrete coordinate has
\[
     \Pr(D=0)=\frac{13}{33},\qquad
     \Pr(D=e)=\frac{80}{33}\,5^{-e}\quad(e=1,2,\ldots).
\]
Thus at the critical bias almost two fifths of the mass is at a discriminant still invisible at the residual cutoff, not at an actual discriminant-zero quadratic. The continuous law specializes to uniform at \(\lambda=0\). As usual, the prime interpretation is via exact Haar densities at each finite depth followed by the depth limit, not a simultaneous prime-cutoff error bound.

## Depth and discriminant weights

In the Haar quadratic write \(r=r_m\). A particular common depth \(K=k<m\) has the factor \(5^{(r-3)k}\) in the biased moment, as each lost common digit costs \(5^{-3}\) and creates five copies of each residual root. At \(u=m-k\), divide the remaining weights by \(5^{(r/2-1)u}\). The nonunit-leading contribution then tends to zero exponentially in \(u\), uniformly for \(r\) near 4.

With unit leading coefficient (probability \(4/5\)), if the discriminant is zero modulo \(5^u\) then there are \(5^{\lfloor u/2\rfloor}\) roots, and the normalized weight is
\[
                    \frac45\,5^{-r(u\bmod2)/2}.
\]
For a nonzero square with gap \(e=u-v_5(\mathrm{disc})>0\), one needs \(e\equiv u\bmod2\). The square-valued discriminant mass is \(\frac25 5^{-(u-e)}\), and the root count is \(2\cdot5^{(u-e)/2}\). The normalized weight is accordingly
\[
                  \frac8{25}\,2^r\,5^{-(r/2-1)e}.
\]
For fixed \(e\), its limiting value is \((128/25)5^{-e}\), occurring in one of the two parity subsequences. These formulas also bound the gap tail by a common summable geometric sequence for bounded \(\lambda\).

Restoring the common-depth factor gives a uniform multiplier
\[
 5^{(r/2-1)m}\,5^{(r/2-2)k}
   =5^m\,5^{\lambda/2}\,5^{\lambda k/(2m)}.
\]
Riemann sums along the two parity subsequences average their constants equally. For \(D=0\) the sum of the two residual parity constants is \(4/5+4/125=104/125\); for \(D=e>0\) it is \((128/25)5^{-e}\). Their sum over \(D\) is \(264/125\), so the parity-averaged constant is \(132/125\). Dividing by the sum gives the discrete law above, and because each mark supplies the same Riemann-sum factor in \(k/m\), the two limits are independent. The terminal \(k=m\) atom has only \(O_\lambda(5^m)\) moment mass, as do bounded residual-depth endpoint contributions, whereas the total is of order \(m5^m\).

Finally the deep marked gate contributes \(25^{r_m}/500\), with the simple and middle sectors contributing only bounded moments. Combine its limit with \(132/125\) and \(5^m=5^n/25\) to obtain the leading constant 33.
