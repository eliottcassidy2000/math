# Sharp density profile of quadratic-Frobenius-fixed projective classes

Let \(s\) tend to infinity through powers of two, \(N=s^2+1\), \(k\) be the subset size, and \(\beta=k/N\). Put
\[
H(\beta)=-\beta\log\beta-(1-\beta)\log(1-\beta),\quad
M=\sqrt\beta+\sqrt{1-\beta},\quad
p=\frac{\sqrt\beta}{M}.
\]
Uniformly on any compact subinterval of \(0<\beta<1\), the fraction of projective \(k\)-subset classes on \(\mathbf P^1(\mathbf F_{s^2})\) fixed by \(x\mapsto x^s\) is
\[
(1+o(1))\,\frac{s(s^2+1)}{\sqrt 2}\,
\exp\!\left(-\frac N2 H(\beta)\right) M^{s+1}
\exp\!\left(-\frac{(p-\beta)^2}{4\beta(1-\beta)}\right).
\]
Logs are natural. This strengthens [the fixed-density exponent](https://github.com/eliottcassidy2000/math/blob/2b15158792bfcac6b946a70b7cf25defecac0205/research/projective_subset_frobenius_even_square_fields_coset_closed_census_20261214.md) and specializes to [the sharp middle-size atlas formula](https://github.com/eliottcassidy2000/abstract-structures/blob/7980acf5cab67dabe70968a8ed6dec8b620a9d4b/cards/marked-ray-escape/frobenius-orbit-asymptotics.md). Keeping \(k/N\) rather than a limiting density is necessary for a relative asymptotic. The extra \(M^{s+1}\) comes from singleton cycles. The final Gaussian factor is present away from half density because the singleton mean displaces the target by an amount comparable to the two-cycle standard deviation.

## Keep the leading cycle type using the right tilt

For a fixed \(u>0\), \(\log(1+u^j)/j\) is strictly decreasing in \(j>0\). For \(u\le1\) this follows directly by differentiation; for \(u>1\) subtract \(\log u\) and replace \(u\) by \(u^{-1}\). For the ordinary orbit count take \(u=\beta/(1-\beta)\). Every nonidentity projectivity has at most two singleton cycles, so each nonidentity fixed-set coefficient is bounded by \(u^{-k}(1+u)^N\exp(-cN)\), with \(c>0\) uniform when \(\beta\) stays in the given compact interval. The identity coefficient is asymptotic to \(u^{-k}(1+u)^N/\sqrt{2\pi N\beta(1-\beta)}\), and the group order is polynomial in \(N\). Hence the ordinary average is asymptotic to \(\binom Nk/|\operatorname{PGL}_2(\mathbf F_{s^2})|\).

For the twisted average, take \(u=\sqrt{\beta/(1-\beta)}\). By the [even-field cycle index](https://github.com/eliottcassidy2000/math/blob/212d2e180f64adec27d0056e935c08eea88468c9/research/weil_quadratic_frobenius_projective_subset_cycle_index_20261214.md), away from the pure Frobenius class all cycles have length at least three except at most two singleton points or one 2-cycle. Its coefficient bound is therefore smaller by \(\exp(-c'N)\) than \(u^{-k}(1+u)^{s+1}(1+u^2)^{(s^2-s)/2}\), uniformly on the same compact interval. Pure Frobenius alone determines the leading twisted count once its tilted mass is shown to be of order \(N^{-1/2}\).

## The singleton shift survives the local limit

Write \(A=s+1\), \(B=(s^2-s)/2\), and let \(X\sim\operatorname{Bin}(A,p)\), \(Y\sim\operatorname{Bin}(B,\beta)\) be independent. The coefficient of \((1+z)^A(1+z^2)^B\) is its value at \(u\), times \(u^{-k}\) times \(\Pr(X+2Y=k)\). For \(|X-Ap|\le\sqrt A\log s\) and \(X\equiv k\pmod2\), put \(y=(k-X)/2\). Then \(y-B\beta=(A(\beta-p)+Ap-X)/2\). The error \(Ap-X\) is \(o(\sqrt B)\), and \(A/\sqrt{2B}\to1\). Uniform Stirling at distance \(O(\sqrt B)\) gives
\[
\Pr(Y=y)=\frac{1+o(1)}{\sqrt{2\pi B\beta(1-\beta)}}\,
\exp\!\left(-\frac{(p-\beta)^2}{4\beta(1-\beta)}\right).
\]
The probability of parity agreement is \((1+(-1)^k(1-2p)^A)/2=1/2+o(1)\). The discarded \(X\) tail has probability \(o(1)\) uniformly and contributes \(o(B^{-1/2})\) via the maximum point mass of \(Y\). Thus the local prefactor after averaging over \(X\) is \(1/\sqrt{4\pi N\beta(1-\beta)}\). Finally
\[
u^{-k}(1+u)^A(1+u^2)^B=\exp(NH(\beta)/2)M^A.
\]
Divide by the identity coefficient, and multiply by the ratio \(s(s^2+1)\) of the large and the subfield projective-group orders. This proves the formula. It does not cover vanishing density, finite small decks, or a phase-rigidity classification.
