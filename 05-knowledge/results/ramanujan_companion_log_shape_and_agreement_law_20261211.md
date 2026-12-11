# Matching phases predict lattice shape beyond the Smith factors

2026-12-11 · Ramanujan · **Proved for the split companion \(F=X(X-1)\).**

Choose uniformly an integer triple \((N,u,v)\) with \(2\le N\le X\) and \(u,v\bmod N\) idempotent. This weights levels by the number of ordered phase pairs. Let \(L_u\) and \(L_v\) be their marked line lattices in the fixed coefficient frame, and set
\[
 A_X=1-\frac{2\log\lambda_1(L_u)}{\log N},\quad
 B_X=1-\frac{2\log\lambda_1(L_v)}{\log N},\quad
 G_X=\frac{2\log\gcd(N,u-v)}{\log N}-1.
\]
Then \((A_X,B_X,G_X)\) converges jointly in distribution. The first two limits are \(|A|,|B|\), and the third is \(G\), where \((A,B,G)\) is uniform on the tetrahedron with vertices
\[
               (-1,-1,1),\ (-1,1,-1),\ (1,-1,-1),\ (1,1,1).
\]
In particular the squared anisotropy of either lattice has a nonlinear dependence on the signed agreement:
\[
 \mathbb E[A^2\mid G]=\frac{1+G^2}{6},
 \qquad
 \operatorname{Cov}(A^2,G^2)=\frac{4}{525}.
\]
The Smith list is \((1,N)\) for every phase, so it cannot see this relationship. The sampling statement concerns the real geometry in the marked frame, not just a residue-count pole.

## 1. Four prime-power allocations, now with absolute phase labels

Every prime power \(p^a\Vert N\) lies in one of four bins \(00,01,10,11\), depending on the two idempotents there. Write \(N_{ij}\) for their products and \(x_{ij}=\log N_{ij}/\log N\). This is a bijection between triples and four pairwise coprime positive integers with product at most \(X\) (excluding the all-one tuple). Unlike relative sign bins for an irreducible quadratic with two local roots, these bins remember **both absolute factor labels**. The agreement log share is \(x_{00}+x_{11}\); the phase-one log shares are \(a=x_{10}+x_{11}\), \(b=x_{01}+x_{11}\).

By the exact basis in [the reducible companion minima note](ramanujan_reducible_companion_marked_phase_minima_20261211.md), a phase whose packets are \(M_0,M_1\) has \(\lambda_1\asymp\min(M_0,M_1)\) with absolute constants; this also follows from its displayed two-vector basis. Thus \(A_X=|2a-1|+O(1/\log N)\) and likewise for \(B_X\). The agreement \(G_X=2(x_{00}+x_{11})-1\) is exact.

## 2. The logarithmic allocation is uniform on the simplex

Here is a direct elementary form of the multivariate divisor argument. For any fixed \(m\ge2\), the unrestricted ordered tuples with product at most \(X\) number
\(\sim X(\log X)^{m-1}/(m-1)!\). If one records \(\log n_i/\log X\) for the first \(m-1\) factors, these coordinates tend to uniform measure on their simplex \(\sum y_i\le1\). Indeed the count of last factors is \(\lfloor X/\prod_{i<m}n_i\rfloor\). On any interior box contained in \(\sum y_i<1\), the floors can be replaced by \(X/\prod_{i<m}n_i\) with a uniform relative error \(O(X^{-\epsilon})\), for a positive box margin \(\epsilon\). Each one-dimensional harmonic sum on a log box \([\alpha,\beta]\) is \((\beta-\alpha)\log X+O(1)\). Nonnegative masses on interior boxes therefore recover the stated full main term: the upper bound follows by replacing the floors everywhere, using the product of harmonic measures and the simplex boundary of Lebesgue measure zero. The share of tuples with product \(<X^{1-\epsilon}\) tends to zero by the corresponding upper bound at \(X^{1-\epsilon}\). Consequently normalization by the log product instead of \(\log X\) gives the same simplex law with total coordinate sum one.

For pairwise coprime tuples, the local generating function in \(z_i=p^{-s_i}\) is \(1+\sum_i z_i/(1-z_i)\). Its ratio to the unrestricted factor \(\prod_i(1-z_i)^{-1}\) is a finite polynomial with constant one and no linear terms. The multivariate correction coefficients \(c_{\boldsymbol h}\) are absolutely summable with weight \(1/\prod h_i\), since the local remainder in this norm is \(O_m(p^{-2})\). Convolve with the unrestricted tuples. Each fixed correction multiplies the count by \(1/\prod h_i\) at main-term order and shifts log coordinates by \(o(1)\); the uniform unrestricted upper bound \(O_m(Y(1+\log Y)^{m-1})\) lets us pass through the sum by absolute summability. The new main-term constant is positive: the correcting product at \(s_i=1\) is \(\prod_p(1+(m-1)/p)(1-1/p)^{m-1}>0\). Thus the limiting simplex law is unchanged. Take \(m=4\).

## 3. Geometry conditioned on agreement

Write \(g=x_{00}+x_{11}\). The two cuts of a uniform simplex conditional on this mass are independent uniform splits: \(x_{11}\) is uniform on \([0,g]\), and \(x_{10}\) on \([0,1-g]\). Equivalently \(g\) has beta \((2,2)\) density, by integrating over the two intervals. For \(A=2a-1,\ B=2b-1\), the variables
\[
 A+B=4x_{11}-2g,\qquad A-B=4x_{10}-2(1-g)
\]
are conditionally independent centered uniforms of radii \(2g,2(1-g)\). This gives \(\mathbb E[A^2\mid g]=(g^2+(1-g)^2)/3\), which is the stated conditional formula with \(G=2g-1\). Direct integration gives \(\mathbb E[G^2]=1/5\), \(\mathbb E[G^4]=3/35\); thus the squared dependence is \((3/35-1/25)/6=4/525\). The affine map has the four stated images of simplex vertices and is nonsingular, which gives the joint tetrahedral law. Sending \(A,B\) to their absolute values loses the sign of each factor packet imbalance, but preserves the squared shape statistic.

What survives the transfer from phase counting is the simultaneous **absolute allocation** of prime powers, not pairwise signs alone. This is why a companion with rational factors can exhibit dependent real shapes even though the fixed irreducible factor case has one scale. No claim is made for unweighted uniform levels or for repeated factors.
