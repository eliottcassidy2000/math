# Fixed extra degrees at high carry caps: a weighted Hermite minimax law

Extend [Euler's first two exact lengths](https://github.com/eliottcassidy2000/math/blob/ae37750915f7147415185710d2ca1abc0148ecac/research/principia-high-cap-first-two-marked-word-lengths.md) and Littlewood's square-root asymptotic. Fix s>=0 and take L=r+s+1. Put a=64/81, K=81^(r+1), B_r=binom(r,floor(r/2)). Let D_s(r) be the least digit cap of an integral unrestricted word at this length with r vanishing marks and prescribed initial carry 17^r. Then
```
D_s(r) / [ K B_r (2/((1+a)sqrt(r)))^s ] -> M_s,
M_s = min_(monic real polynomial P of degree s) sup_(x real) exp(-x²/2)|P(x)|.
```
In particular M_0=1, M_1=e^(-1/2), and M_2=2W(e^(-1)) (W denotes the positive Lambert inverse). Thus each fixed extra digit saves another square-root factor, with an explicit different weighted extremal constant. No assertion is made when s grows with r or about the pinned phase.

## Local binomial difference basis

All words at this length are F(z)=(1-z)^r Q(z), deg Q<=s, Q(a)=K. In the basis Q(z)=sum_(h=0)^s A_h(1+z)^h, signed coefficient magnitudes of the h-th basis vector are those of D_(r,h)(j)=[z^j](1+z)^r(1-z)^h. With x=(2j-r)/sqrt(r), for fixed h,
```
D_(r,h)(j)/(B_r (2/sqrt(r))^h) -> exp(-x²/2) He_h(-x)
```
uniformly on compact x windows, where He_h is the monic probabilists' Hermite polynomial (generating series exp(xt-t²/2)). The convergence also holds uniformly on the full grid in the sense of the corresponding functions evaluated at x. To justify this without loss from cancellation, use the exact identity
```
D_(r,h)(j) = binom(r+h,j)/binom(r+h,h)
             * [t^h](1-t)^j(1+t)^(r+h-j).
```
For t=u/sqrt(r), the last generating polynomial converges coefficientwise at each fixed h to exp(-xu-u²/2), uniformly on compact x. This follows by expanding the logarithm to degree h. Stirling gives the binomial ratio to B_r as 2^h exp(-x²/2), on compacts. For the tails, Stirling and binomial ratio bounds give binom(r+h,j)/B_r<=C_h exp(-c x²) on the whole grid. In the logarithmic expansion at t=u/sqrt(r), the fixed first coefficient is O(1+|x|), and every fixed subsequent coefficient is O_h(1+|x|): even terms are proportional to (r+h)/r^(k/2), odd to (r+h-2j)/r^(k/2). Taking [u^h] after exponentiation therefore gives O_h((1+|x|)^h), which yields an integrable Gaussian bound for the normalized differences. This proves uniform control of the extrema, including off-center indices.

## Optimize the rescaled coefficient vector

Write
```
A_h = K/(1+a)^s * (2/sqrt(r))^(s-h) c_h .
```
The endpoint constraint becomes c_s+sum_(h<s)c_h [(2/((1+a)sqrt(r)))^(s-h)]=1. The normalized cap is exactly max_j |sum_h c_h D_(r,h)(j)/(B_r(2/sqrt(r))^h)|. For any fixed coefficients c_0,...,c_(s-1) choose c_s by the endpoint constraint; then c_s->1 and the cap tends to the corresponding weighted Hermite combination. Its underlying polynomial ranges over all monic polynomials of degree s up to the immaterial leading sign (-1)^s.

Conversely, any family with bounded normalized cap has bounded c_h: evaluate at s+1 distinct fixed real x's by choosing the nearest grid sites. The limiting matrix of Gaussian times Hermite values is invertible, hence its inverses are uniformly bounded for large r. Take a convergent subsequence of the c_h; the endpoint gives c_s=1. The cap liminf is at least the weighted norm of that polynomial. This proves equality for real coefficients.

It also proves equality for integer polynomials. For each real Q with Q(a)=K, subtract the integral constant K and divide by 81z-64 over R[z]; the quotient has degree <=s-1. Round its coefficients to integers and multiply back, adding K. The resulting integral Q' still evaluates to K, differs coefficientwise by O(81+64), and introduces cap error O_s(B_r), negligible compared with K B_r r^(-s/2). This is the exact endpoint-preserving integral lift; the [first threshold analysis](https://github.com/eliottcassidy2000/math/blob/ae37750915f7147415185710d2ca1abc0148ecac/research/principia-high-cap-first-two-marked-word-lengths.md) explains why an integral polynomial satisfying both marks gives an admissible unrestricted word. Rounding the final digit cap to even changes nothing asymptotically.

For s=1 symmetrize to the odd monic polynomial x. For s=2 symmetrize to x²-c. At the optimum c>=0, its negative central peak c balances the two exterior peaks 2 exp(-(c+2)/2); their equality gives c=2W(e^-1).

## Three archive transfers

- [Ferrers Fourier rectangle geometry](../05-knowledge/results/shannon_ferrers_fourier_rectangle_noise_geometry_20261210.md) suggests keeping the full coefficient support, here the finite-difference basis rather than just its endpoint norm.
- [Random domino collision variance](../05-knowledge/results/shannon_domino_random_voltage_collision_variance_20261210.md) suggests checking the normal law in its marked coordinate while bounding the remaining tails separately.
- [Exact all-order totient saddle](../05-knowledge/results/erdos50_totient_arithmetic_all_order_local_saddle_20261210.md) suggests resolving higher-order local modes before minimizing; here the Gaussian and its fixed-degree Hermite derivatives set the coefficient scale.
