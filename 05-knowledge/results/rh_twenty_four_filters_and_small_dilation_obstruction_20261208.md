# Twenty-four phase cells, the four-fifths prime knots, and a small-dilation obstruction

**PROVED:** exact discrete \(5/4\) test and two-sided sampling stability; conditional positivity for smaller, explicitly averaged dilations; an unconditional obstruction to all sufficiently small unsmoothed dilations. **OPEN as an independent route to RH:** eventual unsmoothed nonnegativity at the \(4p/5\) knots and vanishing of the squared quartic defects. The [24-ordinate certificate](rh_dilation_half_prime_pythagorean_20261208/README.md) already proves the sharp input we need here: on RH, unsmoothed positivity uniformly for all ratios at least \(5/4\). This session does not replay that certificate.

## Archive walk: use the typed operations, not just the numerals

I sampled *within* the commit-search results for “24”, “4 5”, and “24 periodicity” (not uniformly across the whole archive). Seed \(\mathtt{0x8f002fd1}\); one 32-bit LCG step \(s\mapsto1664525s+1013904223\) per lane, followed by the index \(s\bmod\text{lane length}\), selected indices \(0,5,6\) from the ten-or-fewer hits returned at ingress. The samples were:

- [The Zsigmondy wheel / order test](https://github.com/eliottcassidy2000/math/commit/b5e79967755c60fcd7fdd3ed0183a6e5e475a8b8): roots of unity can perform an exact order filter. The transferable object is a geometric-sum polynomial, not a covering modulus for primes.
- [The mod-four mirror split that fails](https://github.com/eliottcassidy2000/math/commit/8896d6e7a213380b001876fe7b8d5972ae12cb0f): a balanced outer pair does not make the middle channel have its predicted weight. Here a balanced positive average and a nonvanishing analytic filter are likewise two distinct tests.
- [The old numerical-coincidence corrections](https://github.com/eliottcassidy2000/math/commit/0c1f6405894b6ebdb9f176e7d9a66db4491d4877): an identity with one distinguished 24 is not a periodicity argument. Nearby [CM order 24 projected to order 4](ramanujan_pell_divisor_frontier_20261207/CM19.md) and the [third-hop 24 trails](twenty_four_breadth_first_atlas_20261207/SIDE-TRAILS.md) make the failure mode concrete: a shorter observer can drop precisely the cycle or synchronization coordinate it seemed to measure.

The adjacent [\(7p\) leg comparison](chanpak_primitive_selectors_path_mass_20261207/SELECTORS.md) physically moves the two long sides by \(24\), whereas the [3–4–5 parity charts](rational_cycles_paley7_converse6_20261207/GHOST-345.md) have denominators 12 and 24 over the same triangle. These are separate mechanisms. In the prime-area test the triangle contributes a **difference of squares**, and in the filter construction 24 counts actual marked readings. A bare \(\bmod24\) shadow cannot give the sign.

## 1. The requested prime knots, and what they can detect

Put \(D_r(X)=A(rX)-r^2 A(X)\). For \(r=5/4\), at \(X=4p/5\) the multiplicand test is
\[
 16D_{5/4}(4p/5)
 =\sum_{q\le4p/5}(9q-4p)\log q+
   \sum_{4p/5<q\le p}16(p-q)\log q.
\]
Here \(q\) runs over primes. The coefficient 9 is literally \(5^2-4^2=3^2\), and the negative kernel changes sign at \(q=4p/9\). The exponential is an exact comparison of integer products (move the negative exponents to the denominator). Equality is impossible for prime \(p>5\): the exponent at the prime 2 is \(18-4p\ne0\) and the prime factorization is unique. For \(p,q>3\) in the low band, \(9q-4p\) is a unit modulo 24, since it is odd and is \(-p\bmod3\). That is an exact residue restriction, **not** a lower bound on the quotient relative to 1.

Between consecutive knots \(p/r\) the signed area is concave; hence eventual nonnegativity at the knots is equivalent to eventual nonnegativity on all real heights. Combining the inherited \(5/4\) forward certificate with Landau's converse gives precisely the requested equivalence to RH. It is also equivalent to the [vanishing squared reciprocal-quartic defect](rh_mobius_quartic_prime_area_20261208/README.md#4-a-relational-second-moment-that-measures-the-missing-axis), not a proof of its vanishing.

There is a stronger **unconditional sampling** fact for any fixed \(r>1\): the liminf and limsup of \(D_r(X)/X^{3/2}\) on all real heights equal those on the scaled prime knots (as extended-real limits). In either direction the chord error on an interval of length \(L\) is \(O_r(L(L+1)\log X)\) by the [two-curvature interpolation bound](rh_quartic_mesh_nine_fourths_parity_20261208.md). [Guth–Maynard’s short-interval PNT](https://annals.math.princeton.edu/2026/203-2/p06) bounds the gaps here by \(O_{r,\epsilon}(X^{17/30+\epsilon})\). Choose \(17/30+\epsilon<3/4\); the chord error is then \(o(X^{3/2})\). Dividing the chord by \(X^{3/2}\) gives a positive combination of the endpoint normalized values with total coefficient tending to one. This transfers any finite lower or upper tail bound for the knot values and handles the extended limits as well. Negative failures at scale \(X^{1+\sigma}\), \(\sigma>1/2\), can in particular be found at the actual prime knots, not just between them.

## 2. Twenty-four positive readings: remove angles without hiding a bad zero

Use the normalized signal \(f_r(t)=e^{-3t/2}D_r(e^t)\). For any \(\gamma>0\) and integer \(m\ge2\), use the uniform average over \(m\) shifts \(0,a,\ldots,(m-1)a\), \(a=2\pi/(m\gamma)\). Its multiplier on the zero exponent \(z=\rho-1/2\) is
\[
 P_{\gamma,m}(z)=\frac{1+e^{az}+\cdots+e^{(m-1)az}}{m}.
\]
It vanishes at both \(z=\pm i\gamma\) and has **no zero for \(\Re z\ne0\)**: the roots of the geometric sum are unit-modulus roots of unity. It takes value 1 on the constant bias. Products of these factors retain all those properties. This is the exact root filter transferred from the wheel insight, now with analytic nonvanishing as a separate sidecar. If \(\nu\) is the resulting finite positive shift law, the averaged area reads
\[
 Q_{r,\nu}(X)=\sum_v \nu(v)e^{-3v/2}D_r(e^v X),
\]
and the Mellin transform of \(Q_{r,\nu}(X)/X\) is the old transform multiplied by \(\int e^{(s-1/2)v}d\nu(v)\). Thus eventual positivity of the averaged read still implies RH. Since the coefficients are positive, checking its sign at the **union** of scaled prime knots \(p/(r e^v)\) suffices by concavity. The normalized signal can be smoothed, but it is not legitimate to pretend that the only knots after smoothing are still \(4p/5\).

On RH, eliminate \(N\) pairs of zeros this way. If \(\gamma_1,\ldots,\gamma_N\) are their positive ordinates (any multiplicities at a chosen ordinate are removed), let \(C_* = C-\sum_{j=1}^N 2/(1/4+\gamma_j^2)\), using \(C=2+\gamma_{\!E}-\log(4\pi)\). The surviving amplitude is at most \((r^2+r^{3/2})C_*\) in normalized units, since each filter has modulus at most 1 on the imaginary axis. The square-prime bias is unchanged. Hence the averaged sign is eventually positive on RH whenever
\[
 \sqrt r>(2/3+C_*)/(2/3-C_*).
\]

Two concrete tests follow, using enclosures **already supplied** by the [24-ordinate replay](rh_dilation_half_prime_pythagorean_20261208/replay.js):

- **24 height readings (counting multiplicity):** cancel the first three pairs using factors of orders \(2,3,4\). Then \(C_*<0.0285\), so \(r=6/5\) works. The geometry is a product of three exact cyclic averages, not a postulate of an order-24 zeta symmetry. The concurrent [compact 4–5 filter](rh_four_five_compact_filter_20261208/README.md) obtains a different economy: it needs no ordinates and compresses the outgoing knots to a grid boundary at 5/4. Here the marked ordinate factors give an explicit finite size and small log aperture, but the general knot set is a union, without their 4–5 boundary cancellation.
- **24 canceled pairs:** use 24 two-point factors. Then \(C_*<0.01313\), so even \(r=13/12\) works. For a short rational replay let \(g\) run over the following upper bounds for \(1000\gamma_j\):
  
      14135 21023 25011 30425 32936 37587 40919 43328
      48006 49774 52971 56447 59348 60832 65113 67080
      69547 72068 75705 77145 79338 82911 84736 87426
  
  The sum of \(\lfloor 2\cdot10^{18}/(250000+g^2)\rfloor\) is \(33066376424\). Dividing by \(10^{12}\) gives a lower bound for the canceled mass; subtract from \(C<0.046192\). The threshold test is rational once the lower bound \(\sqrt{13/12}>1.0408\) is squared to check it. The 24 canceled pairs mean a convolution of 24 factors, not 24 individual height readings.

For any prescribed fixed \(r>1\) a finite number of eliminated pairs suffices by absolute summability; this gives a finite averaged sign criterion for RH (and hence for the vanishing defect). It does **not** prove the unsmoothed sign at that smaller ratio. Nor can support compression be justified by measuring only the 24 canceled phases. Positive weights alone do not prevent a new right-half-plane zero of the multiplier: \((2+e^{az})/3\) has zeros with \(\Re z=(\log2)/a>0\). This is where the product-of-cyclic-factors constraint does nontrivial work.

## 3. The unsmoothed problem really has a small-dilation obstruction

**There exists \(\delta>0\) such that, unconditionally, every fixed \(1<r<1+\delta\) has infinitely many negative values of \(D_r(p/r)\) at prime knots.** This does not locate the optimal threshold or refute the requested \(5/4\) inequality. When RH is false, the two signs already oscillate by Landau for every fixed \(r>1\); §1 transfers the oscillations to the knots. The interesting case is RH itself.

On RH write \(b(t)=2/3+S(t)\), where \(S\) is the absolutely convergent zero series in the [prime-area note](rh_prime_area_half_primes_and_quartic_moments_20261208.md). Then \(b\) is continuous and uniformly almost periodic. Let \(H(t)=e^{-2t}A(e^t)\) and \(F(t)=e^{-t/2}b(t)\). The integrated explicit formula gives
\[
 H(t)=1/2-F(t)+E(t),\qquad E'(t)=o(e^{-t/2})
\]
away from prime-power knots as \(t\to\infty\). To justify the derivative without termwise differentiation of the zero series, subtract the exact integrated formula for the full Mangoldt sum. Its elementary remainder is \(O(X)\) with derivative \(O(1)\) for \(X\ge2\), from the linear term and the differentiated trivial-zero tail. The removed higher-power area has derivative \(\sum_{k\ge2}\theta(X^{1/k})=\sqrt X+o(\sqrt X)\) by PNT and Chebyshev. These facts give both \(E=o(e^{-t/2})\) and the stated derivative for the remainder. In particular \(F\) is differentiable at the non-knot points used below.

[Littlewood's negative oscillation](https://matwbn.icm.edu.pl/ksiazki/aa/aa40/aa4034.pdf) gives \(\psi(X)-X=\Omega_-(\sqrt X\log\log\log X)\). The same negative oscillation holds for \(\theta(X)-X\), since \(\psi-\theta=O(\sqrt X)\); points can be taken off the discrete knots. And
\[
 H'(t)=e^{-t}(\theta(e^t)-e^t)+2e^{-t/2}b(t)+o(e^{-t/2}).
\]
Since \(b\) is bounded, there is at least one large non-knot \(t_0\) where \(F'(t_0)=-H'(t_0)+E'(t_0)>0\). For every sufficiently small fixed \(h>0\), this gives \(b(t_0)-e^{-h/2}b(t_0+h)<0\). Uniform almost periodicity of that difference repeats the negative value within a fixed negative margin at arbitrarily large \(t\): first choose a finite zero-frequency truncation with uniformly small tail, then use simultaneous returns of its phases. But for \(r=e^h\),
\[
 D_r(e^t)e^{-3t/2}
   =r^2[b(t)-e^{-h/2}b(t+h)]+o(1).
\]
Thus there are arbitrarily large negatives, and concavity returns each one to a negative scaled-prime knot.

A useful exact formulation on RH is \(\Phi(h)=\sup_t(\log b(t+h)-\log b(t))\); \(b>0\) by \(2/3>C\). Then \(\Phi\) is continuous and subadditive, and the strict tests are \(\Phi(h)<h/2\) for eventual positivity and \(\Phi(h)>h/2\) for arbitrarily large negative knots. At equality the lower-order term matters. The closed set \(\{h\ge0:\Phi(h)\le h/2\}\) is an additive semigroup, contains \([\log(5/4),\infty)\) by the inherited certificate, and has no positive elements near zero by the previous argument. It is not proved to be an interval away from zero.

**Remaining gate.** The \(5/4\) single-prime product, not the easier 24-cell averaged product, is the user's requested observable. The proof still needs an independent arithmetic lower bound for that unsmoothed weighted product, or an upper bound on the Hermitian zero energy forcing the reciprocal-quartic defect to vanish. Parity, residue nonzero, and positive phase filters give exact controls and limits, but none supplies that missing inequality.

**Concurrent explicit cutoff.** The [follow-up cutoff note](rh_5_4_prime_knot_explicit_cutoff_20261208.md) proves the original unsmoothed \(A(p)>(25/16)A(4p/5)\) for every prime \(p\ge(5/4)10^{24}\), taking the repository's verified ordinary RH theorem as an input and supplying an explicit finite-height error bound. It also identifies the same distinction using the Hurwitz 24-cell: the signed fourth harmonic sums to zero while the squared transverse leg sums to 4. Thus the requested sign and defect vanish from that RH input; the independent challenge and the small-dilation obstruction remain as stated above.
