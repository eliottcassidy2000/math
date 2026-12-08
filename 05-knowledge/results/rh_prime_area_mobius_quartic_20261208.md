# Prime area, Möbius folds, and the exact boundary of the eighth wedge

**Status.** The proposed prime-area doubling criterion is equivalent to RH. Quadratic smoothing gives an equivalent eventual *continuous* monotonicity criterion. These are reformulations, not independent proofs of RH. The [checked Lean result](https://math.mit.edu/~drew/shortgrh/) supplies RH for applications of the forward implications.

This joins the [signed frequency packets](collatz_dyadic_signed_prime_frequency_energy_20261208.md), [Euler-jet criterion](signed_transports_and_arithmetic_readouts_20261208.md#4-dirichlet-grh-as-one-euler-jet-row-energy), and [one-eighth wedge and Schoenfeld analysis](eighth_wedge_xor_octonion_schoenfeld_20261206/README.md).

## 1. Doubling really is equivalent to RH

Let \(\theta(x)=\sum_{p\le x}\log p\), \(\psi(x)=\sum_{n\le x}\Lambda(n)\). Put
\[
F_m(x)=\frac1x\sum_{p<x}\frac{(1-p/x)^m}{m!}\log p\qquad(m\ge1).
\]
Then \(F_1(x)=A(x)/x^2=x^{-2}\int_1^x\theta(t)dt\). Write \(P(s)=\sum_p(\log p)p^{-s}\). For \(\Re s>1\), beta integration gives
\[
\int_1^\infty F_m(x)x^{-s}dx=\frac{P(s)}{s(s+1)\cdots(s+m)} .
\]
The scale difference \(F_m(\lambda x)-F_m(x)\), for any fixed \(\lambda>1\), multiplies this transform by \(\lambda^{s-1}-1\), up to an entire bounded-interval term. Arithmetic Möbius inversion gives
\[
P(s)=\sum_{r\ge1}\mu(r)\left(-\frac{\zeta'}{\zeta}(rs)\right)
=-\frac{\zeta'}{\zeta}(s)-\sum_{r\ge2}P(rs).
\]
The second expression continues \(P\) into \(\Re s>1/2\) with the second sum holomorphic there. The multiplier kills the pole at 1 and no zero in \(1/2<\Re s<1\). There are no poles on the real axis in \(s>1/2\) after this filtering: in \((1/2,1)\), \(\zeta(s)\ne0\) by the alternating eta series. The zeta zero-free line at 1 is the usual PNT case.

If the scale difference is eventually nonnegative and there were an off-line zero to the right of \(1/2\), the Mellin transform of its nonnegative tail would have abscissa of convergence at least the real part of that pole. Landau's theorem for nonnegative transforms forces a singularity at that **real** abscissa, a contradiction. In this application Landau follows by expanding the transform about a real \(s_0\) just to the right of the abscissa: as a series in \(s_0-s\) all Taylor coefficients are integrals of nonnegative log moments, so analytic continuation across the real abscissa would imply convergence further left by monotone summation. Functional-equation symmetry now gives RH. This implication holds for every \(m\ge1\) and every fixed \(\lambda>1\).

For the forward direction the [integrated von Mangoldt explicit formula](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/17.0_pp_419_451_Conditional_estimates.pdf#page=2) and the PNT for the removed prime squares give, for \(m=1,2\), under RH,
\[
F_m(x)=\frac1{(m+1)!}-c_m x^{-1/2}
-\sum_\rho \frac{x^{\rho-1}}{\rho(\rho+1)\cdots(\rho+m)}
+o(x^{-1/2}),\qquad
c_m=\frac1{2}\frac{\Gamma(1/2)}{\Gamma(m+3/2)}.
\]
The Riesz formula for \(m=2\) follows by one further integration of the \(m=1\) formula. For the correction sum at squares use \(p/\sqrt x=u\) and the PNT with weights \((1-u^2)^m/m!\); this gives \(c_1=2/3\) and \(c_2=4/15\). Higher powers contribute \(o(x^{-1/2})\). The remainder from the archimedean and trivial-zero terms of the integrated formula is \(O(x^{-1})\).

The absolute zero bound used below is
\[
C=\sum_\rho\frac1{|\rho|^2}=2+\gamma-\log(4\pi)=0.0461914\ldots
\quad\text{under RH}.
\]
Indeed on the line \(\rho(1-\rho)=|\rho|^2\); subtract the Hadamard logarithmic derivatives of the completed \(\xi\) at 1 and 0, use its functional equation, and evaluate \(2\xi'(1)/\xi(1)\). For \(B(x)=A(2x)-4A(x)\), the prime squares contribute \(\tfrac23(4-2\sqrt2)x^{3/2}\), while the absolute contribution of the zeros is at most \(C(4+2\sqrt2)x^{3/2}\), since \(|\rho+1|\ge|\rho|\). Thus
\[
\liminf_{x\to\infty}\frac{B(x)}{x^{3/2}}
\ \ge\ \tfrac23(4-2\sqrt2)-C(4+2\sqrt2)
\ >\ 0.4656 .
\]
In particular \(A(2x)>4A(x)\) for all sufficiently large real \(x\). The same estimate works for each fixed \(\lambda>((2/3+C)/(2/3-C))^2=1.319949\ldots\). The bound on \(\lambda\) is sufficient, not sharp. Also \(F_1(x)<1/2\) eventually under RH, and conversely the same Landau proof applied to \(1/2-F_1(x)\) establishes RH.

## 2. One extra integration gives continuous monotonicity and a prime-knot test

Write \(F_0(x)=\theta(x)/x\) away from prime knots. Direct differentiation yields \(xF_m'=F_{m-1}-(m+1)F_m\). Thus for \(m=2\), using the two proven expansions rather than differentiating an unspecified error,
\[
x F_2'(x)=\frac{2}{15}x^{-1/2}
+\sum_\rho\frac{(1-\rho)x^{\rho-1}}{\rho(\rho+1)(\rho+2)}
+o(x^{-1/2}).
\]
Under RH, \(|1-\rho|=|\rho|\) and \(|\rho+1||\rho+2|\ge|\rho|^2\), so the zero terms cost at most \(Cx^{-1/2}\). Consequently \(\liminf x^{3/2}F_2'(x)\ge2/15-C>0.0871\). Conversely eventual monotonicity of \(F_2\) gives eventual positivity of its doubling difference, hence RH by §1. The continuous version is therefore equivalent, and no choice of dilation is needed.

There are exact discrete witnesses for both tests:

* \(B(x)\) is piecewise affine, with upward slope jumps at \(p/2\) and downward jumps at \(p\). Positivity at all sufficiently large real \(x\) can be checked at the half-prime knots. For example between successive half-prime knots, \(B\) is concave, so its minimum is at an endpoint. At \(x=q/2\) (\(q\) prime),
  \[
  B(q/2)=\sum_{p\le q/2}(3p-q)\log p+\sum_{q/2<p\le q}(q-p)\log p .
  \]
  The negative packet lies below \(q/3\); both remaining packets are nonnegative.
* For quadratic smoothing, \(2x^4 F_2'(x)=\sum_{p\le x}(x-p)(3p-x)\log p\). Between primes this numerator is a concave quadratic with second derivative \(-2\theta(x)\). It suffices to prove its nonnegativity eventually at **prime knots**, again by concavity. At a prime input the condition is exactly \(\prod_{p<x}p^{(x-p)(3p-x)}\ge1\), an integer-exponent product inequality. This is an arithmetic target, not a consequence of pairwise symmetry.

The distinction is real: \(F_1\) is *not* eventually continuously increasing even under RH. By [Littlewood's oscillation theorem](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/1916.Hardy.pdf#page=76), \(\psi(x)-x=\Omega_\pm(\sqrt x\log\log\log x)\), and \(\psi(x)-\theta(x)\sim\sqrt x\). Thus \(xF_1'=\theta(x)/x-2F_1(x)\) changes sign arbitrarily far out, since the smoothed term has bounded \(x^{-1/2}\) error under RH.

In fact under RH **every sufficiently small fixed dilation** \(\lambda=e^h>1\) gives negative \(F_1(\lambda x)-F_1(x)\) infinitely often. To prove this, put \(y=\log x\) and
\[
H(y)=-\tfrac23-\sum_\rho \frac{e^{i\Im(\rho)y}}{\rho(\rho+1)} .
\]
This is uniformly almost periodic by absolute convergence, and \(F_1(e^y)=1/2+e^{-y/2}H(y)+o(e^{-y/2})\). For the derivative comparison use the exact integrated \(\psi\) formula before removing the prime-power term. In that exact formula the nonzero terms other than the nontrivial zeros and main term contribute \(O(x^{-1})\) after normalization, and also \(O(x^{-1})\) after a logarithmic derivative: integrate the constant and \(-\tfrac12\log(1-x^{-2})\) terms of the usual \(\psi\) formula from a fixed lower endpoint. The derivative of the removed powers is \(F_{0,\mathrm{powers}}-2F_{1,\mathrm{powers}}=-\tfrac13 x^{-1/2}+o(x^{-1/2})\) away from knots, by the PNT. Therefore the derivative of \(1/2+e^{-y/2}H(y)\) differs from the derivative of \(F_1(e^y)\) by \(o(e^{-y/2})\) at non-knot points. Littlewood provides such a point \(y_0\) with negative derivative of the former. For every sufficiently small fixed \(h>0\), \(e^{-h/2}H(y_0+h)-H(y_0)<0\). This bracket is uniformly almost periodic as a function of \(y\), so its strict negative value recurs up to arbitrarily small error at arbitrarily large \(y\). The asymptotic for \(F_1\) transfers each recurrence to a negative scale difference. No sharp transition in \(\lambda\) is claimed.

## 3. The geometric Möbius map and the reciprocal quartic

The two Möbius operations are different: arithmetic inversion above removes repetitions of the same prime, while the geometric transform
\[
w=\frac{s-1}{s}
\]
takes the critical line to the unit circle. Conjugation becomes \(w\mapsto\bar w\), and \(s\mapsto1-s\) becomes \(w\mapsto1/w\). For a zero orbit, record the four slots \(w,\bar w,w^{-1},\bar w^{-1}\) with repetitions when slots collide. The polynomial recording the slots is
\[
Q(u)=u^4-a u^3+b u^2-a u+1,
\quad
Q(u)/u^2=v^2-av+(b-2),\qquad v=u+u^{-1}.
\]
The quadratic roots are \(v_0=w+w^{-1}\) and \(\bar v_0\), so its discriminant is \(-4(\Im v_0)^2\). Writing \(w=re^{i\phi}\), \(\Im v_0=(r-r^{-1})\sin\phi\). The circle condition is precisely that this real quadratic have a double root in \([-2,2]\), or \(a^2=4(b-2)\) and \(|a|\le4\). The interval condition excludes real reciprocal points lying off the unit circle. This is a reciprocal-quartic encoding of the whole orbit, not a quartic equation for discovering a zeta zero. The chart \(u\mapsto u+u^{-1}\) is a two-sheeted map of Riemann spheres branched at \(\pm2\) in the target; the RH circle projects to the interval between its branch values.

The [old one-eighth wedge](eighth_wedge_xor_octonion_schoenfeld_20261206/README.md) genuinely has signed axis swaps and wall corrections (its multiplication table has smaller orbits at square-root walls). The analogous half-sized orbit here is real: on the critical line reciprocal and conjugate slots coincide. But centered zeta symmetries form a four-element group, \(z=s-\tfrac12\mapsto z,-z,\bar z,-\bar z\). A genuine octant quotient would require an extra symmetry such as \(z\mapsto iz\); this is incompatible with infinitely many zeros of unbounded ordinate inside a bounded-width vertical strip. The Riemann–Siegel \(-\pi/8\) phase shift and Schoenfeld's \(1/(8\pi)\) constant are the two distinct effects distinguished in the old note, not generators of an octant symmetry of the zeros.

## 4. One obstruction, distinct real and complex readings

* In the \(\pi(x)-\operatorname{li}(x)\) reading, partial summation transfers a power bound on \(\theta(x)-x\) to a prime-count error bound, not an eventual sign. The error oscillates. The [Schoenfeld coefficient and its derivation](eighth_wedge_xor_octonion_schoenfeld_20261206/README.md#4-which-eight-occurs-in-the-prime-error) concern a two-sided bound on that unsmoothed observable.
* The area reading integrates first and then asks for a sign. Its transfer function \((\lambda^{s-1}-1)/(s(s+1)\cdots(s+m))\) removes the real density pole but none of the off-line zero poles. Prime squares give a positive scaled margin only after their removal from the prime-power count.
* The [frequency-window reading](collatz_dyadic_signed_prime_frequency_energy_20261208.md) tests the same poles in a band of complex phases; it needs a one-sided upper bound on a signed pair statistic rather than a positive area difference. The [Euler-jet reading](collatz_dyadic_uniform_dirichlet_euler_jets_20261208.md) tests uniform growth across the cutoff and degree.
* The reciprocal quartic sees the same possible poles as a failure to collapse a four-slot orbit onto its mirror wall. This encodes what is to be excluded; it supplies neither the prime-knot inequalities nor the signed pair bound.

For an independent proof by this route, the cleanest next arithmetic target is the concave quadratic prime-knot inequality in §2. The square-term calculation explains why the sign is true under RH, but importing that calculation with critical-line control would not give a new proof.
