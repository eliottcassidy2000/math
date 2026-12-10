# Integral conjugate Pollock pairs: a two-term census and a factor of two

For positive integer \(n\), an integral conjugate pair means the unordered arguments \(a\pm b\sqrt{-3}\), \(b\ge0\), with trace sum of centered tetrahedral polynomials equal to \(n\). By the [integral coordinate reduction](lagrange_pollock_conjugate_bad_factors_prime_integral_census_20261210.md), even in the full Eisenstein integer ring it is enough to use integers \(a,b\), solving
\[
                         a(a^2-9b^2-1)=3n.
\]
There is always the universal pair \((a,b)=(-3n,n)\). Count **pairs with multiplicity over targets** \(1\le n\le X\) and let \(P(X)\) count positive \(a\), and \(N(X)\) count negative \(a\) with the universal pair omitted. Then
\[
\begin{aligned}
 P(X)&= C X^{2/3}+\frac{\zeta(1/2)}{\sqrt6}\sqrt X+O(X^{1/3}),\\
 N(X)&=2C X^{2/3}
          +\left(\frac1{\sqrt6}+\frac1{\sqrt3}\right)
                    \zeta(1/2)\sqrt X+O(X^{1/3}),\\
 C&=\frac{3^{2/3}}{12}\,B(1/2,1/3).
\end{aligned}
\]
Thus negative extras occur at asymptotically twice the positive rate. The two square-root corrections differ because one side has one surviving thin cusp and the other has two. In particular the number of **distinct** targets with an extra pair is \(X^{2/3+o(1)}\); a density-one set has just the universal integral conjugate pair, despite the [infinite rational conjugate families](lagrange_pollock_binary_elliptic_generic_generator_conjugate_density_20261210.md). None of these counts is for pairs of positive ordinary tetrahedral indices.

## Row counts in coordinates adapted to the null line

Put \(M=X^{1/3}\). On the positive side set \(A=a\) and \(d=A-3b\). Then \(d\ge1,\ A\ge d,\ A\equiv d\bmod3\), and the equation becomes
\[
                         3n=A(2Ad-d^2-1).
\]
Conversely these conditions give the positive side except for \(A=d=1\), which has target zero. For each \(d\) the upper endpoint for \(A\) is the positive root of \(A(2Ad-d^2-1)=3X\). It differs by at most \(1/(2d)\) from the root with \(-1\) deleted, since the root formula
\((B+\sqrt{B^2+24dX})/(4d)\) has derivative at most \(1/(2d)\) in \(B=d^2+1\). Only \(d\le(3X)^{1/3}+O(1)\) can occur, by evaluating at \(A=d\). Rounding each row to the specified residue costs \(O(1)\), uniformly. Thus, with \(L=3^{1/3}\),
\[
 P(X)=\frac M3\sum_{1\le d\le LM}
           \frac{\sqrt{(d/M)^2+24/(d/M)}-3d/M}{4}
                                    +O(M).                 \tag{1}
\]
The bounded number of rows at the upper endpoint when passing to the ideal inequality changes the count by \(O(1)\).

On the negative side put \(A=-a\) and \(d=3b-A\). The universal pair is exactly \(d=0\): it forces \(3\mid A\), \(n=A/3\). A negative \(d\) cannot give positive \(n\), because positive distinct integer squares differ by at least one. The extra side has \(A,d\ge1,\ A+d\equiv0\bmod3\), and
\[
                         3n=A(2Ad+d^2+1).
\]
In the ideal region deleting \(+1\), at least one of \(A,d\) is \(\le M\), and the whole square \([0,M]^2\) is in the region. Count the \(A\le M\) rows and the \(d\le M\) rows, then subtract the square. Replacing exact by ideal changes \(O(M)\) pairs: in fixed-\(A\) rows the upper endpoint for \(d\) changes by at most 1 (a square root with its radicand shifted by 1), and in fixed-\(d\) rows the quadratic formula moves the \(A\)-endpoint by at most \(1/(2d)\). Each count is \(1/3\) of its real row length up to \(O(1)\); counting the congruence inside the square likewise costs \(O(M)\). Consequently
\[
\begin{split}
 N(X)={}&\frac M3\sum_{1\le A\le M}
              \left(\sqrt{(A/M)^2+3/(A/M)}-A/M\right)\\
       &+\frac M3\sum_{1\le d\le M}
              \frac{\sqrt{(d/M)^2+24/(d/M)}-d/M}{4}
        -\frac{M^2}{3}+O(M).                                \tag{2}
\end{split}
\]
This split matters: a single family of rows runs out to order \(\sqrt X\) and its floor errors would obscure the secondary term.

## Read the square-root correction before passing to area

For a fixed \(L_0>0\), if \(f(u)=c\,u^{-1/2}+g(u)\) with \(g\) of bounded variation on \([0,L_0]\), then
\[
 M\sum_{1\le j\le L_0M} f(j/M)
 = M^2\int_0^{L_0} f(u)\,du
                 +c\,\zeta(1/2)M^{3/2}+O(M).
\]
Subtract the singular term and use the bounded-variation Riemann-sum estimate; for the singular sum use \(\sum_{j\le N}j^{-1/2}=2\sqrt N+\zeta(1/2)+O(N^{-1/2})\), from Euler summation. Each regular remainder in (1)–(2) is \(O(u)\) with bounded derivative at zero, and smooth elsewhere on its fixed interval. In (1) the singular coefficient, including the residue factor \(1/3\), is \(1/\sqrt6\). In (2) the two singular coefficients are \(1/\sqrt3\) and \(1/\sqrt6\), respectively. This proves exactly the claimed second terms with error \(O(M)\).

For the leading terms, residue \(1/3\) in \((A,d)\) is precisely the Jacobian \(1/3\) of changing back to \((A,b)\). Thus the two area constants are the areas for scaled coordinates \(A>0,b\ge0\) under \(0<A|A^2-9b^2|\le3\), split by \(3b<A\) or \(3b>A\). Set \(v=3b/A\) and integrate \(A\) first. The respective constants become
\[
 \frac{3^{2/3}}6\int_0^1(1-v^2)^{-2/3}\,dv,\qquad
 \frac{3^{2/3}}6\int_1^\infty(v^2-1)^{-2/3}\,dv .
\]
The first integral is \(\tfrac12 B(1/2,1/3)\), the second \(\tfrac12 B(1/6,1/3)\). Their ratio is \(\Gamma(1/6)\Gamma(5/6)/\Gamma(1/2)^2=2\) by reflection.

For replay, the positive count at integer \(X\) can be obtained by counting \(b\ge0\) with
\(A^2-1-\lfloor3X/A\rfloor\le9b^2\le A^2-2\) in each row \(A\ge1\). The negative extra count uses \(3b>A\) and \(9b^2\le A^2-1+\lfloor3X/A\rfloor\). Both row loops may stop at \(\lceil2\sqrt X+1\rceil\), since any nonzero integer gap \(|A-3b|\) costs quadratically in \(A\). For example \(X=10^8\) gives \(P=151471,N=299794\), and \(X=10^{10}\) gives \(P=3326413,N=6625010\).

Finally \(a\mid 3n\) and each signed divisor determines at most one \(b\ge0\), bounding the number of pairs per target by \(2\tau(3n)=n^{o(1)}\). Dividing the total extra count by this target-wise upper bound gives the distinct-target lower exponent \(2/3-o(1)\); the total extra count itself is the matching upper bound. Including the one universal pair per target yields mean multiplicity \(1+3C X^{-1/3}+O(X^{-1/2})\).
