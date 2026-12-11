# Summing the fixed Pollock staircase recovers the four-coordinate primitive sieve

The [fixed-additive staircase](https://github.com/eliottcassidy2000/math/blob/799271959e88cf943ccd0d11fc39249e55609eea/05-knowledge/results/cauchy_pollock_fixed_additive_staircase_20261211.md) has a two-coordinate primitive factor \(\rho_p/p^2\) at primes dividing both gaps. The [growing grazing tube](https://github.com/eliottcassidy2000/math/blob/3f2afc7b4d8ee9a0b5fd31a009aa00cb04575b8a/05-knowledge/results/riemann_pollock_grazing_leading_constant_primitive_sieve_20261211.md) uses \(\rho_p/p^4\). Summing out the gap fibers recovers the second law from the first, with an error term.

Use the staircase notation. Let \(a_\sigma(j,g)\in[0,1]\) denote the conditional density of the two free residue coordinates at the original period \(L\), with all CRT and primitive constraints at primes dividing \(L\). Set \(A_\sigma=L^{-2}\sum_{j,g\bmod L}a_\sigma(j,g)\) and \(\Pi=\prod_{p\nmid5L}(1-\rho_p/p^4)\). Then for large \(\tau\), the fixed additive count on one sheet satisfies
\[
\lim_{Y\to\infty}Y^{-1/4}B_{Y,\sigma}(\tau)
=\mathcal C\,(16/15) A_\sigma\Pi\,(\tau-\sigma\beta)^{5/2}
+O_L(\tau^{3/2}).
\]
This is an iterated limit, not a uniform joint-\(Y,\tau\) assertion. The additive budget is fixed instead of proportional to \(m^{1/6}\), so the radial integrals in the two formulations need not have the same numerical constant.

For \(p\nmid5L\) a bad residue can only occur if \(p\mid j,g\), and then there are \(\rho_p\) bad choices among the \(p^2\) free-coordinate pairs. Indeed, all bad four-coordinate states are \(a=t\mathbf1-Ev\) for cubic roots \(v\); their gaps are zero and their two free coordinates identify \(v\) injectively. At 5 the sum already rules out bad residues. So
\[
\delta_{\sigma,j,g}=a_\sigma(j,g)
\prod_{\substack{p\mid j,g\\p\nmid5L}}(1-\rho_p/p^2).
\]
Expand the finite product over squarefree divisors \(d\mid j,g\), with weight \(w(d)=\mu(d)\prod_{p\mid d}\rho_p/p^2\) on \((d,5L)=1\). Write \(T=\tau-\sigma\beta\) and \(f_T(x,y)=[T-(x+y)/2]_+^{1/2}\). For \(j=du,g=dv\), multiplication by \(d\) permutes the period coordinates, preserving \(A_\sigma\). Apply upper and lower corner sums to the \(L^2\) residue sublattices. Since the function is decreasing in both coordinates, the difference is bounded by the axes' edge integrals in strips of width \(O_L(d)\), plus a corner, yielding
\[
\sum_{u,v\ge1}a_\sigma(du,dv)f_T(du,dv)
=(A_\sigma/d^2)\int_{\mathbb R_{\ge0}^2}f_T
+O_L(T^{3/2}/d+\sqrt T)
\quad(d\le2T).
\]
The integral is \(4T^{5/2}\int_0^1 s(1-s)^{1/2}ds=16T^{5/2}/15\). Absolute summability of \(w(d)\) bounds the total error by \(O_L(T^{3/2})\); \(|w(d)|\le1/d\) shows that extending the main sum beyond \(2T\) costs \(O(T^{1/2})\). Its coefficient is exactly \(\sum_d w(d)/d^2=\Pi\).

The two missing sieve dimensions are precisely the two gap coordinates: reaching the zero-gap fiber at a prime costs \(p^{-2}\), and the bad states then occupy \(\rho_p/p^2\) of that fiber. The discrete square-root onsets sum to the continuous \(5/2\) power, without modifying the primitive factor on any fixed layer.
