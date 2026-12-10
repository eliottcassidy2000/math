# A logarithmic triangle shrinks the beta-GRH sign test below a thirteenfold band

The [26X rational spline](beta_grh_compact_positive_prime_band_sign_20261210.md) uses exact rational stencil weights. If we permit a specified rational rounding of the weights, change the weight from \(p^{-2}\) to \(p^{-1/2}\) and center the compact kernel at Mellin parameter zero. The resulting sign comparison uses only
\[
                  X<p<\frac{49}{4}X .
\]
It is still a pure eventual sign condition equivalent to beta GRH, and no computed zeros are needed. This is a different representation from the exact rational spline, not a claim that its polynomial coefficients can be used unchanged.

Put \(L=\log(7/2)\), define the positive log-triangle \(K(u)=(1_{[0,L]}*1_{[0,L]})(u)\), and consider
\[
 Q(X)=\sum_p \chi_4(p)\,p^{-1/2}K(\log(p/X)).
\]
The eventual sign \(Q(X)\le0\) is equivalent to beta GRH. Under GRH, for all sufficiently large \(X\) there is a strict margin \(Q(X)<-0.03/\log X\). One can test it at integer \(X\), using rational approximations within \(X^{-2}\) to the individual weights \(p^{-1/2}K(\log(p/X))\), while comparing the cutoff \(4p<49X\) exactly. This produces finite rational comparisons with no tolerance in the sign.

## The Mellin weight is centered at zero

The transform of the triangle is
\[
 M(s)=\int_0^{2L}e^{-su}K(u)\,du=\left(\frac{1-e^{-Ls}}s\right)^2,\qquad M(0)=L^2 .
\]
Its nontrivial zeros all lie on the imaginary axis. First put in a \(\log p\) factor and replace \(p^{-1/2}\) by \(p^{-1/2-v}\), \(0\le v\le1\). Mellin inversion of the analog with Mangoldt weights has integrand
\[
 M(s)\,[-L'/L(1/2+v-s,\chi_4)]\,X^{-s}.
\]
Start with \(\Re s< -1/2\) and shift right to \(\Re s=v+1/4\) under GRH. The zero terms are \(-M(v-i\gamma)X^{-v+i\gamma}\). The remainder is \(O(X^{-v-1/4})\) uniformly in this range of \(v\): on either strip \(M(s)=O((1+|\Im s|)^{-2})\) and the usual logarithmic-derivative bounds apply on the shifted line and horizontal contours avoiding zero ordinates. The ordinary prime-square main term to subtract is \(\frac12 M(v)X^{-v}\) by the prime number theorem, uniformly with relative \(o(1)\) on the fixed exponent interval, since the rescaled band is fixed. Cubes and higher powers cost \(O(X^{-v-1/6}\log^2 X)\) by counting perfect powers. Integrate \(v\) from zero to infinity to remove \(\log p\). The part \(v\ge1\) contributes \(O(X^{-1/2})\) absolutely, using the compact band. In the other part the weight \((\log X)X^{-v}\,dv\) selects \(v=0\) in the main coefficient and in the \(\ell^1\) upper bound on the zero terms. Thus the prime-square contribution to \((\log X)Q(X)\) is \(-L^2/2+o(1)\), and the oscillations have absolute budget at most \(\sum_\gamma |M(-i\gamma)|+o(1)\).

## A certified budget without listing zeros

As in the squared-gate proof,
\[
 \mathfrak S=\sum_\gamma ((3/2)^2+\gamma^2)^{-1}
       =\tfrac23\Lambda'/\Lambda(2).
\]
For this narrower gate use the elementary strengthening \(\Lambda'/\Lambda(2)<0.230\). One rational check uses the alternating beta series through denominator \(61\) for an upper bound on \(L'(2)\) and through \(59\) for a lower bound on \(L(2)\), giving respectively \(L'(2)<0.0822\), \(L(2)>0.9158\). (The derivative starts with zero at denominator 1 and positive at denominator 3, so at denominator 61 use the next denominator 63 for the positive last term if using an alternating upper bound; the same \(0.0822\) bound holds there.) Combine \(.5(\log(4/\pi)+2-\gamma-2\log2)<0.140\) with these inequalities, or use the sharper bound \(0.1391\) for that gamma-plus-conductor term to verify \(0.230\) with room. The logarithms can be bounded by their elementary atanh series. It follows that \(\mathfrak S<23/150\). Pairing conjugate zeros gives \(\gamma^2>2/\mathfrak S-9/4\), and therefore
\[
 \sum_\gamma |M(-i\gamma)|
 \le4\sum_\gamma\gamma^{-2}
 < 4\,\frac{23/150}{1-(9/8)(23/150)}
 <0.742.
\]
Meanwhile \(\log^2(7/2)/2>0.784\). These bounds leave more than \(0.04\) before the asymptotic error, proving the stated \(0.03\) margin.

## Converse and discrete implementation

For the log-free series the Mellin transform on \(X\ge1\) is \(M(s)\) times the prime series \(\sum_p\chi_4(p)p^{-(1/2-s)}\), up to an entire lower-cutoff correction, initially for \(\Re s<-1/2\). The prime series is \(\log L(1/2-s,\chi_4)\) minus terms holomorphic for \(\Re s<0\). An off-line zero with \(\Re\rho>1/2\) creates a logarithmic singularity at \(s=1/2-\rho\) in \(-1/2<\Re s<0\). There \(M\) never vanishes, and there is no corresponding real singularity because beta is positive on the positive real axis. An eventual one-sided sign, with any upper error \(O(X^{-\eta})\), \(\eta>0\), contradicts Landau's real singularity theorem for a nonnegative Mellin tail after subtracting a large multiple of \(X^{-\eta}\).

For integer knots the rational rounding error is \(O(X^{-1})\) by the number of terms; the move from integer to real \(X\) is \(O(X^{-1/2})\) since \(K\) is Lipschitz and only \(O(X)\) primes in a fixed-factor range can enter the difference, each with weight \(O(X^{-1/2})\). Thus the eventual signs on the rounded integer test imply the necessary one-sided envelope on real \(X\). The rational approximations can use bisection for the square roots and the geometric-remainder logarithm series, making each comparison exact once the rounding convention is set.
