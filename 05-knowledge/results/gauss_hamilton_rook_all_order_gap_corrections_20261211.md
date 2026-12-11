# All-order gap corrections for the Hamilton first-contact rook proxy

This is a continuation of [the uncorrected rook projection](https://github.com/eliottcassidy2000/math/commit/baa65eada84fcefc9ef55f973cb8dabff70d941c). Write M=m+1, u=1/M, r=1-u, p_t=u r^(t-1), and Z for the actual mean-one first-contact factor of the random-mask Hamilton compiler. At a legal sign monomial A, with distinct hit sites and distinct coupons, let k be its size and g_j be the unmarked waiting slots while j of those k coupons remain. Set v_j=u g_j and a=k(k-1)/2. The uncorrected proxy has coefficient product p_t on these monomials and zero elsewhere.

For a formal variable z define
```
C_d(v) = a/d - sum_(j=1)^k [(j^(d+1)-j)/(d+1)] v_j,
B_d(v) = [z^d] exp(sum_(b>=1) C_b(v) z^b).
```
Let V_q multiply each legal proxy coefficient by sum_(d=0)^q u^d B_d(v), leaving illegal coefficients zero. In particular V_0 is the original rook proxy and V_1 weights each monomial by 1+u C_1(v).

**For every fixed q>=0,**
```
M^(2q+2) E[(Z-V_q)^2]
  -> exp(1/2) E[B_(q+1)(E_1,...,E_K)^2],
```
where K~Poisson(1/2) and, conditional on K, the E_j are independent exponentials of rates 2j. All constants after the factor exp(1/2) are strictly positive rational numbers. The first two are
```
q=0: 491/3072
q=1: 1005432581/1698693120 = 0.5918859440603373...
```
Thus one extra gap statistic already improves the root mean square error from order M^(-1) to order M^(-2), with a sharp constant. The procedure gives all fixed orders, not a claim uniform as q grows.

## Coefficients rather than a fitted expansion

For the actual coefficient divided by the uncorrected coefficient, the exact expression is r^(-a) product_j[(1-ju)/r^j]^g_j. Expanding its logarithm gives sum_(d>=1) u^d C_d(v) exactly, since the linear terms in log(1-ju)-j log(1-u) cancel. This is convergent as j<=m<M. The coefficient C_1 can also be read from pairs: sum_j binom(j,2)g_j counts every pair once per unmarked slot before the earlier of its two hits. Higher C_d preserve the histogram of outstanding labels, not the entire schedule.

For fixed k under squared uncorrected coefficient weighting, first sample k independent geometric sites with parameter 1-r^2 and restrict to distinct sites. Its scaled gaps converge to the stated E_j; the distinctness indicator tends to one. For k<=floor(log M), Taylor's formula bounds the log at the true u by u times a fixed polynomial in k and 1+u max(t_i); its positive part is bounded by C u k^2. The remainder after cutting the log at degree q is bounded by u^(q+1) times another such polynomial (expand log where ku<1/2 and sum the geometric remainders). Taylor's remainder for the exponential is at most a constant times the (q+1)-st power of the log magnitude times exp of its positive part. Expanding the finite Taylor terms and discarding degrees above q retains the same bound, with polynomials depending only on q. Consequently the squared coefficient residual divided by u^(2q+2) has a summable polynomial-in-k bound against 1/k!: the scaled geometric maximum has moments bounded by k times the corresponding single-site moment. For fixed k the scaled residual converges to B_(q+1)(E), with the same argument at q+1 giving the remainder and higher geometric moments giving uniform integrability. The omitted k>floor(log M) tail remains smaller than any fixed power of u. For Z use its two-copy tie bound by 1/k! at each degree. For the corrected proxy use its coefficient polynomial in k,u max(t_i), with the uniform geometric-moment bound, times 1/k!. Orthogonality and the limiting squared weight 2^(-k)/k! give the displayed limit.

For rationality, at fixed k each finite moment is a polynomial in k with rational coefficients: factors (j^(d+1)-j)/(d+1) multiplying E_j become (j^d-1)/(2(d+1)) multiplying a rate-one exponential; joint moments of sums are finite combinations of power sums of these polynomials. Poisson factorial moments are rational. For strict positivity take k=2: the highest degree in E_2 in B_(q+1) comes from C_1^(q+1)/(q+1)! and is nonzero.

## Exact second constant

For k fixed let W_j be independent rate-one exponentials, A=C_1(E)=a-sum a_j W_j and D=C_2(E)=a/2-sum b_j W_j, with a_j=(j-1)/4, b_j=(j^2-1)/6. Then B_2=D+A^2/2. Put mu=E A, nu=E D, and write S_2=sum a_j^2, T_2=sum b_j^2, S_3=sum a_j^3, S_4=sum a_j^4. The exact mean square is
```
nu^2 + T_2
+ nu(mu^2+S_2) + 2mu sum(a_j b_j) - 2 sum(a_j^2 b_j)
+ [mu^4 + 6mu^2 S_2 - 8mu S_3 + 3S_2^2 + 6S_4]/4 .
```
In the Newton basis binom(k,j), its coefficients at degrees 0 through 8 are
```
0, 0, 63/128, 2887/288, 10813/128, 7993/24,
736945/1152, 18585/32, 25515/128.
```
Multiply coefficient j by 1/(2^j j!) and sum for the stated fraction. A rational replay through k=12 had zero subsequent differences in degrees 9–12. This sharp expansion concerns random masks, not a deterministic Rule 30 or arithmetic progression guarantee.
