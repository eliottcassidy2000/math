# Schanuel atlas: from Vieta shadows to totient cumulants and the Q4 saddle

**Status:** PROVED linear, valuation, and Fourier statements; CONDITIONAL algebraic-independence statements; Erdős 50 and Schanuel remain OPEN. 2026-12-07.

## Inheritance across the repository

- [S116h, transcendental-base commas](../../../04-computation/transcendental_bases_s116h.py) retained \(\log\pi\) as the side coordinate of the \(e,\pi\) commensurability question. Numerical commas are not equalities.
- [S138, Vieta and the two arithmetics](../../../07-reflections/vieta-and-where-the-two-arithmetics-split-the-primes-macmini-S138.md) and [S353, Vieta versus the LRC pair-sum ruler](../../../04-computation/vieta_duality_klein_S353.py) use the two coordinates that reconstruct a pair: sum and product. An algebraic sum and product would make both \(e,\pi\) algebraic; the separate status of either does not follow.
- [S414, product-only moments](../../../01-canon/theorems/THM-1580-product-shadow-one-sided-all-degrees.md) separates the additive side and the product \(AC\) in the zero-charge moment expansion. The transformation \((A,C)\mapsto(\lambda A,\lambda^{-1}C)\) preserves that readout. This is an actual invariant, not a Schanuel deduction.
- [S605, resonance lattices](../../../07-reflections/resonance-lattices-everywhere-s605.md) separates exact relations from near relations in Collatz, LRC, and Fourier expansions. The totient head below has no nontrivial exact signed prime-log relations but plenty of near relations.
- [S636 and its discriminant](../../../07-reflections/quadratic-pi-e-carrier-s636.md) show at least two of \(e+\pi,e\pi,e-\pi\) are transcendental. [S638's lonely-shadow theorem](../../../07-reflections/pi-e-lonely-shadow-fallout-s638.md) adds the \(\log\pi\) gate and transverse Newton power sums. [S639's carrier atlas](../../../07-reflections/obstruction-carrier-atlas-s639.md) and [S640's product ledger](../../../07-reflections/resonance-product-ledger-s640.md) make the separation between the displayed scalar and the hidden information explicit.
- [THM-3226, the unbalanced Q4 tournament saddle](../../../01-canon/theorems/THM-3226-unbalanced-q4-unequal-saddle-and-transcendence-wall.md) provides a different exact conditional use of Schanuel: transcendence of the product radius implies non-P-recursiveness. The saddle parameter and aspect ratio are already transcendental unconditionally; radius transcendence is not.
- [THM-3012, the Ramanujan quarter-series](../../../01-canon/theorems/THM-3012-central-binomial-quarter-series-and-the-spherical-euclidean-wall.md) is a warning not to turn a failed closed-form fit into a transcendence claim. Its later addendum actually finds the lemniscatic \(\Gamma(1/4)^2\) reduction for \(S(4)\).

**One proof-scope correction.** [The separate S414 log-prime versus circle-integral note](../../../07-reflections/transcendence-class-discriminator-X-is-log-prime-not-pi-klein-S414.md) claims its different expression types exclude equality by Baker/Lindemann–Weierstrass. This is not justified for a general rational function of \(\pi\) with algebraic coefficients. Baker excludes a nonzero algebraic-linear relation among \(1,\pi\) and prime logs, not a relation involving \(1/\pi\) or \(1/\pi^2\). For the asserted broader separation, Schanuel would suffice: apply it to \(i\pi\) and independent prime logs. The symbolic expression-type distinction survives; the unconditional inequality does not follow from that argument alone. [Baker versus Schanuel, original exposition](https://msp.org/ent/2023/2-1/ent-v2-n1-p05-p.pdf).

## 1. The totient logarithm change of coordinates is unimodular

For a complete prime prefix \(p\le y\), write \(a_p=-\log(1-1/p)\). Then
\[
a_p=\log p-\sum_{q<p}v_q(p-1)\log q.
\]
In increasing prime order this is an integer unit-triangular transformation. Thus all finite rational Euler-product addresses in the head have unique signed log coordinates; the same holds for integer multiplicities, not just subset bits. The proof is the largest participating prime in a putative relation. In ordinary terms, the maximal selected prime survives in the reduced denominator of the ratio. By Baker, the \(a_p\) are even linearly independent over the algebraic numbers. By Schanuel, they would be *algebraically independent*. These statements concern exact equalities; none is uniform control of near collisions.

## 2. Same head, two genuinely different moment readings

Let \(Y_y=\sum_{p\le y}B_pa_p\) with independent \(B_p\sim\operatorname{Bernoulli}(1/p)\). The multiplicative-coordinate moments are all rational:
\[
\mathbf E e^{-kY_y}=\prod_{p\le y}\left(1-\frac1p+\frac1p(1-1/p)^k\right)
\qquad(k\in\mathbb Z_{\ge0}).
\]
The additive log cumulants are
\[
C_j=\sum_{p\le y}c_j(1/p)a_p^j,\qquad
c_j(u)=\sum_{\ell=1}^j(-1)^{\ell-1}(\ell-1)!\,{j\brace\ell}\,u^\ell .
\]
For any \(m\) with at least \(m\) primes \(m<p\le y\), the first \(m\) log cumulants are **jointly algebraically independent conditional on Schanuel**. Indeed, for each of those primes and \(j\le m\), the numerator of \(p^jc_j(1/p)\) modulo \(p\) is \((-1)^{j-1}(j-1)!\ne0\). The Jacobian of the \(m\) cumulant polynomials on these \(m\) formal log variables is nonzero: the monomials of its determinant are distinct permutations of exponents \(0,\dots,m-1\), all with nonzero coefficients. The Jacobian criterion gives independence in the variables, and Schanuel permits evaluation. Unconditionally the first cumulant is a nonzero rational combination of prime logs and is transcendental by Hermite–Lindemann (clear denominators before exponentiating).

So the same finite head has a rational multiplicative moment tower but conditionally algebraically independent log cumulants. This is the Vieta add/multiply distinction applied to a concrete measured object, not a numerical analogy. The finite assertion does not pass to infinite-head cumulants under limits.

## 3. What the exact resonance calculation sees and misses

Put \(\Phi_y(t)=\mathbf E e^{itY_y}\) and \(b_p=1/p\). For each fixed \(y,k\ge1\), expanding the \(k\)-fold products and taking a long-time Cesàro average gives the exact identity
\[
\lim_{T\to\infty}\frac1T\int_0^T|\Phi_y(t)|^{2k}\,dt
=\prod_{p\le y}\sum_{j=0}^k \binom kj^2 b_p^{2j}(1-b_p)^{2(k-j)}
\asymp_k(\log y)^{-2k}.
\]
Only equal multiplicities of **each individual prime** survive, by the unit-triangular lemma. The local factor is \(1-2k/p+O_k(p^{-2})\), giving the final order by Mertens. No Schanuel is needed. This does not estimate the near-diagonal terms when \(y\) and the observation scale move together: already some prime pairs \(p,q\) in each large dyadic prime block differ by \(O(\log p)\) by the PNT and pigeonhole, so \(|a_p-a_q|\ll\log p/p^2\).

A concrete consequence at the [Erdős 50 rational probe](README.md): for a non-anchor rational ratio \(x=A/B\), an address \(R/P\) in a window of width \(O(h)\) satisfies \(1/(BP)\le |R/P-x|\ll h\). Thus its unnormalized reciprocal weight \(1/R=O_x(h)\). At the near-critical cutoff \(y(h)\) the actual atom weight is \(O_x(h/\log(1/h))\) by Mertens. A finite positive derivative would therefore require \(\gg\log(1/h)\) **distinct addresses in each fixed nondegenerate scaled window** for all small \(h\), not one exceptional address, with the weighted head mass simultaneously balanced in translated windows. Equality classification and algebraic independence do not provide that cluster estimate. This is the precise surviving obstruction at \(x=3/4\).

## 4. An unconditional prime-log separation for the Q4 saddle

Use the notation of THM-3226: \(e^t=1+p,\ e^{2s}=1+p^{-2}\), \(p\) transcendental, \(s/t=(p+1)/(p^3+p)\). Then
\[
\operatorname{span}_{\mathbb Q}(s,t)
\ \cap\
\operatorname{span}_{\mathbb Q}\{\log\alpha:\alpha\in\overline{\mathbb Q}_{>0}\}
=\{0\},
\]
and \(s,t\) are independent over \(\mathbb Q\). To prove both claims at once, clear rational denominators in a possible identity. Exponentiating twice gives, for integers \(u,v\), the requirement that \((1+p^{-2})^u(1+p)^{2v}\) be algebraic. If \((u,v)\ne(0,0)\) this is a nonconstant rational function of \(p\): the first factor has a zero at \(i\), detected when \(u\ne0\), and the second has a zero at \(-1\), detected when \(v\ne0\). A nonconstant algebraic-coefficient rational function of a transcendental number cannot take an algebraic value. This is a proved separation from rational spans of logs, **not** an unconditional separation from arbitrary algebraic-coefficient spans or a proof that \(st\) is transcendental.

Conditional on Schanuel, apply it to \(s,t,i\pi\) and any finite prime log basis. These inputs are rational-linearly independent by the preceding lemma, the imaginary coordinate, and unique factorization. Their exponentials are algebraic over the field of the inputs because \(p\) is algebraic over \(s/t\). Thus Schanuel makes \(s,t,\pi\) and those prime logs jointly algebraically independent. A second application including \(1\), now independent of the previous inputs, adds \(e\) to this joint list. In particular the finite totient log cumulants and the Q4 product \(st\) do not merely have separate conditional transcendence results: they are conditionally independent together, by the Jacobian argument on disjoint coordinate groups.

**Bottom line.** Vieta recovers exact hidden coordinates, Baker removes linear collisions, and Schanuel would remove algebraic collisions. The remaining Erdős 50 step is different: control the collective mass of *near*-colliding log addresses at moving precision. None of the exact-independence statements is a substitute for that estimate.
