# The exact Euler density of the near-quarter rational-divisor sieve

Let \(L=\log\log X\) and \(A>0\) be fixed. In the [ratio-bank quartic sieve](https://github.com/eliottcassidy2000/math/commit/bf9fa984a0e17aa2d7765de5707313cafcf0c8ed) the residual weights \(1/\varphi(m)\) have an exact leading Euler density. Combined with [growing the ratio cutoff band by band](https://github.com/eliottcassidy2000/abstract-structures/commit/bf44bb3e82da17ead005ecd1df8efd19881a125c), the exceptional estimate \(O_{A,\eta}(X e^{-\eta L^4})\) holds for every
\[
\eta < \frac{3}{14\zeta(3)}\int_0^A\min(u/2,1)^2\,du.
\]
For \(A\le2\) this is \(A^3/(56\zeta(3))\); for \(A\ge2\) it is \(3(A-4/3)/(14\zeta(3))\). This is a constant achieved by this explicit method, not a maximal possible constant or a solution for all primes.

## Progression weights instead of the harmonic minorant

In a fixed coprime cell \(p=r\bmod B\), fix coprime \(a,b\le S\), put \(D=ab\), and sum over one band \(H<m\le M\), \(m=-r\bmod4D\). Use \(1/\varphi(m)=m^{-1}\sum_{d\mid m}\mu(d)^2/\varphi(d)\). For \(d\) odd and \((d,D)=1\), imposing \(d\mid m\) gives one progression of modulus \(4Dd\). Other \(d\)'s give no terms. Integral comparison gives the contribution \(\log(M/H)/(4Dd)+O(1/H)\), uniformly even when the progression has no points in the band. Define
\[
C_0=\tfrac14\prod_{\ell>2}\left(1+\frac1{\ell(\ell-1)}\right),\qquad
W(D)=\prod_{\substack{\ell\mid D\\\ell>2}}
        \left(1+\frac1{\ell(\ell-1)}\right)^{-1}.
\]
Summing the comparison for \(d\le M\) and completing the absolute main-term product gives
\[
\sum_{\substack{H<m\le M\\m=-r\ (4D)}}\frac1{\varphi(m)}
=\frac{\log(M/H)} D C_0 W(D)
+O\!\left(\frac{\log M}{H}+\frac{(\log M)^2}{DM}\right).
\]
Here \(\sum_{d\le M}1/\varphi(d)\ll\log M\) follows from the same divisor convolution and the convergent series \(\sum\mu(d)^2/(d\varphi(d))\); partial summation bounds the omitted tail of that convergent series by \(O(\log M/M)\). Summing the errors over the box costs \(O(\log M)\) when \(H\ge S^2\), negligible on a fixed band of logarithmic width proportional to \(L\).

## Why \(\zeta(3)\) appears

To sum over the coprime box, write \(F(a,b)=\mathbf 1_{(a,b)=1}W(ab)\). At each prime the local exponent weight is 1 at \((0,0)\), \(c_\ell\) if exactly one exponent is positive, and 0 otherwise. Here \(c_2=1\), and for odd \(\ell\), \(c_\ell=(1+1/(\ell(\ell-1)))^{-1}\). Taking the double Dirichlet convolution difference with the two harmonic factors gives the local polynomial
\[
1+(c_\ell-1)(x+y)+(1-2c_\ell)xy.
\]
Its coefficients, weighted by \(1/(ab)\), form an absolutely convergent product, also with one logarithmic moment. Indeed the terms of degree one have coefficients \(O(\ell^{-2})\), and degree two has a bounded coefficient weighted by \(\ell^{-2}\). Convolving back by the two harmonic sums now gives
\[
C_0\sum_{a,b\le S}\frac{F(a,b)}{ab}
=K(\log S)^2+O(\log S).
\]
One way to control truncation is to bound the missing coefficient tail using its first moment in \(\log(ab)\). The product \(K\) is \(C_0\) times the above local polynomials at \(x=y=1/\ell\). At odd \(\ell\) multiplying by its factor in \(4C_0\) simplifies **exactly** to \(1-\ell^{-3}\). At 2 the polynomial is \(1-2^{-2}=3/4\). Thus \(K=\tfrac14(3/4)(1-2^{-3})^{-1}/\zeta(3)=3/(14\zeta(3))\). The harmonic minorant instead loses this cancellation.

## Finite bands give the stated constant

Use a fixed partition of \([0,A]\) in the variable \(\log m/L\). On a band \((u,v]\) choose \(S=\lfloor(\log X)^\delta\rfloor\) with \(0<\delta<\min(u/2,1)\), or no contribution at \(u=0\). Then every \(m>(\log X)^u\) exceeds \(2S^2\), so distinct ratios have distinct classes as before. Freeze all bands in one CRT cell using \(4\operatorname{lcm}(1,\ldots,\max S)\), still \(X^{o(1)}\). The class-weight estimate and the rational box identity give
\[
\sum_{m\text{ in band}}\sum_{\text{eligible }(a,b)}\frac1{\varphi(m)}
=(K(v-u)\delta^2+o(1))L^3
\]
uniformly in the cell. The auxiliary prime mass adds \((1-\epsilon+o(1))L\) by the same [Siegel–Walfisz argument](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf) with fixed \(Y=\exp((\log X)^\epsilon)\). Disjoint bands preserve the distinct-root argument at each auxiliary prime. Pick a finite partition and \(\epsilon>0\) approaching the desired coefficient from below, then thin and apply the existing Bonferroni argument with \(k=O(L^4)\). No growing partition and no interchange of a sieve limit with a varying cutoff exponent is required.

Three inherited ingredients are kept separate: the [single-antipode harmonic constant](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f) supplies the progression convolution, the [Erdős #25 overlap product](https://github.com/eliottcassidy2000/math/commit/2be85f38180d1d7b2d63609bfdd154ba318f466f) motivates retaining the bad local factor instead of treating it as independent, and the [A203069 collar wheel](a203069-collar-wheel-two-site-coverage.md) supplies the cellwise viewpoint. This calculation identifies a sieve mass, not the distribution of distinct successful rows.
