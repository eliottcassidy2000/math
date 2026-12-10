# The exact weighted product-collision phase transition

2026-12-10. This sharpens the bounded-box transport estimate by Euler used in the concurrent [pinned Pollock Gaussian residue transition](https://github.com/eliottcassidy2000/math/commit/fef3f625483578370774d0ba33f4432e5170cf12). The latter closes the log-power gap for the cubic case by a separate prime-denominator sieve. The transition is between diagonal pairs of factorizations and pairs whose factors share primes in all positions. At the critical weight there is exactly **one** factor of \(\log\log R\), not an unspecified power. This is an integer product result, not an every-residue or prime-sieve estimate.

Fix \(r\ge2\), \(0<z\le1\), and let \(a_m=\#\{(x_1,\ldots,x_r)\in[1,R]^r\cap\mathbf Z^r:\prod_i x_i=m\}\). With \(\Omega\) counting primes with multiplicity,
\[
 \sum_m a_m^2 z^{\Omega(m)}
 \asymp_{r,z}
 R^r(\log R)^{\max\{r(z-1),\,r^2z-2r+1\}}
 \begin{cases}\log\log R& z=1/r,\\1&z\ne1/r.\end{cases}
\]
All constants are for fixed \(r,z\). In particular the critical cubic energy is of exact order \(R^3(\log R)^{-2}\log\log R\).

## Upper bound: the only two endpoint faces that can tie

For any equal-product pair, distribute each prime exponent in a nonnegative integer matrix with row and column exponents prescribed by the two tuples. This writes the tuples as products of the rows and columns of some positive integer matrix \(u_{ij}\). Summing over such matrices may overcount, which is harmless above. The weight is exactly \(\prod_{ij}z^{\Omega(u_{ij})}\).

Let \(L=\lfloor\log_2 R\rfloor\) and \(k_{ij}=\lfloor\log_2 u_{ij}\rfloor\). Row and column sums are at most \(L\). [Selberg–Delange](https://tenenb.perso.math.cnrs.fr/PPP/On-SD.pdf) bounds the mass in box \(k\) by a constant times \(2^{\sum k}\prod (1+k_{ij})^{z-1}\). The input also works at \(k=0\), by increasing the constant. Put \(h=rL-\sum k\). Complete \(k\) to an integer matrix \(k'\) of exact margins \(L\) by distributing the \(h\) row and column deficits. For fixed \(k',h\) there are at most \((1+h)^{r^2}\) choices of the additions; replacing \(k\) by \(k'\) in its polynomial weight costs at most \((1+h)^{r^2(1-z)}\). Summing the resulting polynomial times \(2^{-h}\) reduces the upper bound to \(O(R^r)\) times the exact-margin sum of \(\prod (1+k_{ij})^{z-1}\).

Triangulate the \(r\times r\) Birkhoff polytope using its permutation vertices. In one simplex write \(k'=\sum_{j=1}^M t_j P_j\), \(t_1\ge\cdots\ge t_M\ge0\), \(\sum t_j=L\), allowing all finitely many orders. Put \(b_j=\lfloor\log_2(1+t_j)\rfloor\); then \(b_1=\log_2 L+O_r(1)\). For fixed bins the number of integral matrices is \(O_r(\prod_{j=2}^M2^{b_j})\), since the affine inverse to a fixed simplex has rational coefficients with a fixed denominator, and \(t_1\) is determined by the others. If \(e_j\) is the union support size of its first \(j\) permutation vertices, an entry first appearing at \(j\) is comparable on the \(1+k'_{i\ell}\) scale to \(2^{b_j}\), within constants depending only on \(r\). The contribution of the bins is therefore at most a constant times
\[
 2^{\sum_{j=1}^M E_j(b_j-b_{j+1})},\qquad
 E_j=(j-1)-(1-z)e_j,\quad b_{M+1}=0.
\]

The row–column graph of a permutation union has components of matched sizes \(n_i+n_i\), \(1\le i\le c\), \(\sum n_i=r\). The rank of all row and column equations on that support is \(2r-c\) (orient its bipartite incidence matrix). Affine independence and the bound \(e_j\le\sum_i n_i^2\le(r-c+1)^2+c-1\) imply
\[
 E_j\le z e_j-2r+c
 \le z((r-c+1)^2+c-1)-2r+c.
\]
This is strictly convex in \(c\), so the maximum \(E_*\) is at \(c=r\) or \(c=1\), giving the two stated exponents. Equality at \(c=r\) requires \(j=1\), a single permutation. Equality at \(c=1\) requires \(e_j=r^2\) and \(j-1=(r-1)^2\), hence \(j=M\) in a full-dimensional simplex. Subtract \(E_* b_1\) from the displayed bin exponent. Each increment with \(E_j<E_*\) has a geometric cost; increments with equality are not penalized, but their sum is specified by \(b_1\) and the others. With only one equality there is no extra factor. There can be two equalities only for \(z=1/r\), at the permutation corner and the full simplex, giving \(O(1+b_1)\) choices. If no equality all bin increments can be bounded by a convergent geometric product. This proves the upper estimates.

## Lower bound: disjoint logarithmic annuli with unique transport

For \(z<1/r\) use only identical ordered factorizations; by the same one-variable mean they already contribute \(\asymp R^r(\log R)^{r(z-1)}\). For the other regimes put \(L'=L-r-2\). For any integer scale \(T\) sufficiently large with \(T\le c_r L\), take integral exact-margin matrices of margins \(L'\) having off-diagonal entries between \(c'_rT\) and \(C'_rT\), diagonals comparable to \(L\), and cardinality \(\gg_r T^{(r-1)^2}\). Explicitly start with all off-diagonals \(4r^2T\) and the uniquely determined common diagonal. Vary the top-left \((r-1)^2\) entries by arbitrary integers in \([0,T]\), extending the increments by zero row and column totals. All entries remain in the claimed ranges on choosing \(c_r\) small. Associate \(u_{ij}\in[2^{k_{ij}},2^{k_{ij}+1})\) to each such matrix. All row and column products are \(<R\).

Use only choices with the \(r^2\) integers \(u_{ij}\) pairwise coprime. They have unique transport among all integer matrices producing the same pair: at each prime there is just one possible row and one possible column, or recover \(u_{ij}\) as the gcd of the two corresponding products. Thus these boxes can be summed below, provided they are distinct.

Here pairwise coprimality retains a fixed positive proportion of weighted box mass, uniformly as the smallest side \(X\) tends to infinity. To see this, the one-variable mean in a dyadic interval \([X,2X)\) is \(\asymp_z X(1+\log X)^{z-1}\); complete multiplicativity gives probability \(z/\ell+o(1)\) of divisibility by a fixed prime \(\ell\). Joint divisibility at fixed distinct primes has the product limit by the same mean, and inclusion–exclusion gives independence in the limit. Across the entries these distributions are independent by construction. Consequently the probability that no two entries share any fixed finite set of primes is bounded below in the limit by a positive constant independent of that set: each prime has failure probability \(O_r(\ell^{-2})\) and positive success probability. For an arbitrary prime \(\ell\le2X\), the same mean upper bound gives
\[
 \Pr(\ell\mid u)\ll_z\frac1\ell
  \left(\frac{1+\log X}{1+\log^+(X/\ell)}\right)^{1-z}.
\]
For two sides with minimum \(Y\), the product bound is \(O(\ell^{-2})\) for \(\ell\le\sqrt Y\). For \(\sqrt Y<\ell\le2Y\) it is \(O((1+\log Y)^{2(1-z)}\ell^{-2})\): the larger side is either \(\ge(2Y)^2\), in which case its log ratio is bounded, or its log is comparable to \(\log Y\). Summing bounds the effect of primes above a fixed cutoff \(Z\) by \(O(1/Z)+o(1)\). This proves the uniform positive proportion.

Each \(T\)-annulus thus contributes
\[
 \gg_{r,z} R^r L^{r(z-1)} T^{(r-1)^2+r(r-1)(z-1)}
 =R^r L^{r(z-1)}T^{(r-1)(rz-1)}
\]
up to a positive constant. For \(z>1/r\) take \(T\asymp_r L\); it gives the full-support exponent. At \(z=1/r\) take a geometric sequence from a sufficiently large constant to \(c_r L\), with ratio exceeding \(C'_r/c'_r\). The off-diagonal log ranges are disjoint, so unique transport gives \(\gg\log L\) disjoint contributions of the same order. This proves sharpness. The case \(z=1\) is included; the coprimality proof then just uses ordinary counts.

## What this does not transfer

The critical factor describes many scales approaching one permutation corner, not extra independent factors in the product. The exact prime-residue threshold needs control of congruent but *unequal* products and of the prime-modulus average; these estimates do not provide that, or change the log-power gap by themselves. Pointwise mixing in a larger window remains a complementary [prime-center result](https://github.com/eliottcassidy2000/math/commit/48620ec5). The [Tate axis criterion](riemann_absolute_tate_axis_rank_descent_20261210.md) offers another example of finding the exact surviving coordinate scale, but its logarithm lattice has no multiplicative collision count. Counting balanced support components before discarding degree information is also analogous to [small-defect Moore-board exclusions](https://github.com/eliottcassidy2000/math/commit/9534c82d); no graph-existence claim transfers.
