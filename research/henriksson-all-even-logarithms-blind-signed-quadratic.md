# All-even logarithmic blindness in degree 25

This strengthens [the marked square comparison](https://github.com/eliottcassidy2000/math/blob/308614147cd1b0c6cb938d7269ae5b48fe32735b/research/henriksson-opposite-prime-packets-square-trace-and-aliquot-firewall.md) in a different register. On the [ten-window marked correction](https://github.com/eliottcassidy2000/math/blob/59d0ec267318eddb7ebb16764f9380369cfa59df/research/henriksson-fractional-bessel-tail-ten-windows.md), a different degree-25 Euler polynomial makes *every even logarithmic coefficient* at each marked prime identical under reversal of the marked sign, yet the repaired global zero phases still shift by half a period for any fixed 1/2<c<(18+2sqrt(6))/25. The repaired primes are not asserted to agree. This is a construction in the full Selberg class on the stated analytic input, not classical GRH.

## A signed reciprocal pair inside 25

Use

    P_t(z)=(1-tz+z²) A(z),
    A(z)=(1-z²)(1+z⁴)(1+z⁸)(1-z⁹).

The degree is 25, the linear coefficient is -t, and for real |t|≤2 all roots are on the unit circle. Reversal t -> -t negates the two reciprocal phases from the quadratic while fixing the other 23. Thus the even coefficients of -log P_t and -log P_-t agree at *every* order. The linear log coefficient already distinguishes the signs. Ordinary Dirichlet coefficients are a different readout: the common factor A can mix parities, and we make no unlimited claim about them.

The unmarked polynomial is P_0=(1-z^16)(1-z^9). The powers of two telescope the sign-insensitive quadratic contribution into a high-degree unmarked register, leaving room for contraction even though the sign lives on a genuine two-dimensional rotation. This is the algebraic version of keeping the odd sheet in the earlier aliquot comparison rather than paying for more even reads.

## Euler contraction with the new denominator

Fix beta in the admissible ten-window range, with beta>max(c,22/25). The correction T now has norm at most 1.1 for large L: in the forward-window proof choose the relative size of the first window small enough that the sum of absolute interpolation weights is at most 1.05, then take L large for the small kernel norm. The same pointwise bound applies, with constants depending on the fixed choice.

Use the coefficient norm |z|_beta=sum_n |z_n|n^(-beta). Write B_p=1-P_(t_p)(e_p), with multiplication interpreted as Dirichlet convolution. The coefficient l1 norm of A(e_p) is at most 1.44 at beta≥22/25, since p^(-beta)≤2^(-22/25); that of A(e_p)-1 is at most .44. The constant part of sum_p ||B_p|| is bounded by sum_p(p^(-9beta)+p^(-16beta)+p^(-25beta))<.006, using the elementary n≥2 integer tail bound.

On |t|_beta≤1/16, b:=sum_p ||B_p||≤.006+1.44/16=.096. In the locally convergent Euler expansion, the difference after removing e_1 and linear prime coefficients has norm at most

    .006 + .44/16 + b²/(1-b) < .044,

and Lipschitz constant at most .44+1.44[(1-b)^(-2)-1]<.77. The geometric majorant permits all ordered products, so also bounds the product over the named primes. Plant O(L^(bc)) coefficients of magnitude one near L^b, b=25/3, with either common sign. Their |.|_beta norm is o(1). On the repair ball |u|_beta≤.055, the total t=v+u lies within 1/16 for large L. The fixed-point map T(e_1+v+Euler remainder) has norm ≤1.1·.044+o(1)<.055, and Lipschitz constant <1.1·.77. The separate pointwise estimate makes repaired |t_p|<1. Gaussian reciprocity and the usual splitting of Mellin then give the degree-25 completion, and unit-circle local factors give Ramanujan divisor bounds exactly as in the input.

## New Mellin background, same phase shift

Below Y=L^(25/2) the repaired coefficients are those of the background Z(s)=zeta(16s)zeta(9s) and its additive planted linear shifts. Every pair of planted primes exceeds Y. The local ratio P_0/P_(t_p)=1+t_p z+O(z²), so no omitted term at a marked prime can enter below Y. The fixed rectangle error bounds from the correction are unchanged. For the truncated background, let B(n) be the coefficient of Z. Its elementary cumulative bound is sum_(n≤T) B(n)≪T^(1/9): sum over u in u^16 v^9≤T and use convergence of sum u^(-16/9). This gives a power-small direct tail after truncation (exponent 1/9-sigma), both with and without the marked shift.

For the reflected error at real part sigma, a truncation at T gives sum_(n≤T) B(n)n^(sigma-1)≪(1+T^((sigma-8/9)_+))log(2T). In the unmarked term the error exponent is bounded by 25(1-2sigma)+(25/2)(sigma-8/9)_+; in the marked term at sigma=c it is bounded by (25-b)(1-2c)+(25/2-b)(c-8/9)_+. Both are strictly negative for c>1/2. Narrow the fixed rectangle to retain these margins. Therefore at s=c+w/log L, the models normalized by Z(s) are 1+exp(-bw) and 1-exp(-bw), locally uniformly. Rouché gives the distinct half-period patterns. An observer of every even prime-power *logarithm* at every named planted prime sees identical reports, not just a long finite prefix; an observer of the odd tap sees the sign immediately.

Archive cross-links: the [two-port signed cycle](https://github.com/eliottcassidy2000/math/commit/08426eecccc0675f5b7a128cf0dfb4d660e821fb) supplies the earlier delay by path length; here parity projection identifies two entire marked spectral sequences. The [absolute-shtuka mixed-word lattice test](https://github.com/eliottcassidy2000/absolute-shtuka/commit/c8795c8c25486ad726dbab2cb4a10f26dbc83a36) is a separate example of recording a missed direction rather than increasing the precision of the same read.
