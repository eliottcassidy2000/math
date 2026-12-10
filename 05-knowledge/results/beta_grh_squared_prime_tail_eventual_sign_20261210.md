# A squared prime-tail gate gives a pure eventual-sign criterion for beta GRH

The [consecutive-wheel one-sided envelope](square_divisor_primorial_one_sided_beta_grh_20261210.md) still needs a tolerance in its test. Combining its prime-tail channel with the older [square-prime margin for integrated prime area](https://github.com/eliottcassidy2000/math/commit/9fa0487ae67a446ae9f9397c405d5ee0e68496b0) gives a strict **sign** test. No zero ordinates are needed for the quantitative margin.

Let \(\chi=\chi_4\) be the real nonprincipal character modulo 4 and set
\[
 F(X)=\sum_{p>X}\frac{\chi(p)\log p}{p^2}(1-X/p)^2.
\]
Then GRH for \(L(s,\chi)=\beta(s)\) is equivalent to \(F(X)\le0\) for all sufficiently large \(X\). In fact under GRH,
\[
 F(X)<-0.004\,X^{-3/2}
\]
eventually. Equivalently there is a finite **rational** sign test at every sufficiently large integer \(X\): keep just primes satisfying \(X<p\) and \(p^4\le X^7\), and replace \(\log p\) by any fixed rational approximation within \(X^{-2}\). The resulting sum must be nonpositive. This is an equivalence, not an independent proof of its arithmetic sign.

## The prime-square term beats all the line zeros

Put \(B(s,3)=2/[s(s+1)(s+2)]\) and apply Mellin inversion to the squared gate, first with \(\Re s\in(0,1)\). For the Mangoldt series with \(\chi(n)\), the Mellin integrand is \(-L'/L(2-s,\chi) B(s,3)X^{-s}\). Shift the line right to \(\Re s=7/4\) under GRH. The only crossed poles occur at \(s=2-\rho\), where \(\rho\) is a nontrivial zero of beta. The resulting contribution is
\[
 -\sum_\rho B(2-\rho,3)X^{\rho-2}+O(X^{-7/4}).
\]
The sign comes from shifting right; the residue of \(-L'/L(2-s)\) at \(s=2-\rho\) is the positive multiplicity. The cubic decay of \(B\) makes the zero sum absolutely convergent. For the shift, on the new vertical line the standard partial fraction bound for \(L'/L\) away from the zero line is \(O(\log^2(2+|\Im s|))\); the horizontal edges may be taken on a sequence avoiding the \(O(\log t)\) zero ordinates per unit interval by \(\gg1/\log t\), with the same sufficient power of the log.

Subtract the prime-square term. By the prime number theorem,
\[
 \sum_{p>\sqrt X,\ p\ne2}\frac{\log p}{p^4}(1-X/p^2)^2
 =\left(\tfrac12 B(3/2,3)+o(1)\right)X^{-3/2}
 =\left(\tfrac8{105}+o(1)\right)X^{-3/2}.
\]
Indeed use the unweighted \(\theta\) measure, substitute \(u=p^2\) after its main-term replacement, and retain the factor \(1/(2\sqrt u)\). Third and higher prime powers are \(O(X^{-5/3}\log^2 X)\) by dyadic counting of perfect powers. Thus the prime-square term supplies a negative constant; it is not part of the oscillatory linear combination.

For the zeros, set \(\Lambda(s)=(4/\pi)^{(s+1)/2}\Gamma((s+1)/2)L(s,\chi)\). Its centered Hadamard product gives, on GRH,
\[
 \mathfrak S:=\sum_\rho \frac1{(3/2)^2+\Im(\rho)^2}
   =\frac23\frac{\Lambda'}{\Lambda}(2)<\frac16 .
\]
For the strict upper bound only \(\Lambda'/\Lambda(2)<1/4\) is needed. The gamma plus conductor term is \(\tfrac12\log(4/\pi)+\tfrac12(2-\gamma-2\log2)<0.140\). The alternating beta series gives \(L(2)\ge8/9\); the five-term alternating upper bound through \(+\log(11)/121\) gives \(L'(2)<0.092\), so \(L'/L(2)<0.104\). The centered factorization has no real zero at \(1/2\), because the alternating beta series is positive on the positive real axis. By conjugation each zero pair contributes at least \(2/[(3/2)^2+\gamma^2]\) to \(\mathfrak S\), hence \(\gamma^2>39/4\). Thus \(|4-\rho|>\sqrt{22}\), and \(|3-\rho|\ge|2-\rho|\) gives
\[
 \sum_\rho |B(2-\rho,3)| \le
 \frac{2\mathfrak S}{\sqrt{22}}<\frac1{3\sqrt{22}}.
\]
The difference \(8/105-1/(3\sqrt{22})>0.005\); allowing the prime-square asymptotic error proves the margin asserted above.

## Converse and exact finite test

The Mellin integral of \(F\) on \(X\ge1\), initially for \(0<\Re s<1\), is
\[
 B(s,3)\sum_p\frac{\chi(p)\log p}{p^{2-s}}+R(s)
\]
where \(R\) is holomorphic for \(\Re s>0\), from removing the integral over \(0<X<1\). For \(\Re s<3/2\) the omitted Mangoldt prime powers are holomorphic, so an off-line zero with \(\Re\rho>1/2\) produces a pole at \(s=2-\rho\). It cannot be canceled by the multiplier. The continued Mellin transform has no real singularity in \(0<s<3/2\), since \(L(w,\chi)>0\) for real \(w>0\). If \(-F\) is eventually nonnegative, its Mellin integral cannot have this configuration: the abscissa of convergence is at least 1 (the integral converges for \(s<1\), so its right-hand convergence boundary is \(\ge1\)), at most \(\Re(2-\rho)<3/2\), and Landau's theorem for a nonnegative Mellin tail forces a real singularity there. Clipping the initial finite range does not change this conclusion. The functional equation then excludes zeros on either side of \(1/2\).

For the stated rational truncation the total omitted tail is \(O(X^{-7/4}\log X)\) and the rounding error is \(O(X^{-3})\). These are \(o(X^{-3/2})\), so the strict margin proves the integer inequalities under GRH. Conversely those inequalities imply \(F(X)\le O(X^{-5/3})\) first at integer \(X\), then at all real \(X\) by the bound \(F'(X)=O(X^{-2}\log X)\): the quadratic gate has zero value and derivative at each entering prime knot. Apply Landau to \(C X^{-5/3}-F(X)\), which is eventually nonnegative and introduces no singularity before \(s=3/2\). The prime cutoff \(p^4\le X^7\), rational gate weights and logarithm approximations can all be evaluated by integer comparisons; e.g. use the power series for \(\log((1+t)/(1-t))\) after reduction by powers of two, with a geometric remainder bound.
