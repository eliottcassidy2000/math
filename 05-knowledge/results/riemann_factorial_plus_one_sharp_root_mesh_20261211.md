# The sharp nonunit root mesh at factorial order \(p^a+1\)

December 11, 2026. Let \(p\) be an odd prime, \(q=p^a\), \(a\ge1\), and \(P\) be monic and even of degree \(q+1\) over \(\mathbb Z_p\). Suppose \(v_p(P(k))\ge V=v_p((q+1)!)\) for all integers \(k\). The [earlier root-cluster theorem](riemann_factorial_fixed_divisor_p_adic_root_clusters_20261210.md) extracts a simple rational root in every *unit* class modulo \(q\). The nonunit classes instead lose one guaranteed digit for every additional \(p\) in the center, down to a half-depth central disk.

**The exact mesh.** Set \(D=\lceil a/2\rceil\). For \(0\le d<D\), every disk
\[
               v_p(x-u)\ge a-d,\qquad v_p(u)=d,\quad u\in\mathbb Z
\]
contains exactly \(p^d\) roots, with multiplicities, in an algebraic closure. The central disk \(v_p(x)\ge a/2\) contains exactly \(p^{a-D}+1\) roots. The disks in the outer annuli are read with centers modulo \(p^{a-d}\). These claims account for all \(q+1\) roots. The radii are sharp for even saturated polynomials, already for polynomials divisible by \(x^2\) when \(a\ge2\). The sharp examples do not claim tournament realizability.

## Translated Gauss valuation: ties affect shape but not degree

Put \(E_j(x)=\prod_{i=0}^{j-1}(x-i)\). Write \(P=E_{q+1}+\sum_{j\le q}c_j E_j\). By finite differences \(v_p(c_j)\ge V-v_p(j!)\), and evenness determines \(c_q=q(q+1)/2\) of valuation \(a\). Indeed it must cancel the coefficient of \(x^q\) in \(E_{q+1}\).

On the disk \(x=u+\pi^h y\) use a scale of valuation \(h\) (here only integer and half-integer depths are used, so write \(\pi^h=p^h\) in a finite extension). For \(m=\lfloor h\rfloor\), \(\theta=h-m\), define
\[
 B_h=\sum_{\ell=1}^m q/p^\ell+\theta q/p^{m+1}.
\]
Each translated knot contributes the smaller of \(h\) and its distance valuation from \(u\). Thus \(B_h\) is the Gauss valuation for \(E_q\). For \(E_j\), a consecutive set of \(j\) knots gives at least \(\lfloor j/p^\ell\rfloor\) knots matching \(u\) at each level \(\ell\), also for the fractional part at level \(m+1\). Combining with the finite-difference bound, for \(j<q\) this implies
\[
 v_{\rm Gauss}(c_j E_j(u+p^hy))\ge B_h+a-h .
\]
In fact the difference \(\lfloor q/p^\ell\rfloor-\lfloor j/p^\ell\rfloor\) is at least one at **every** \(\ell\le a\). After subtracting the levels already paid by the translation, \(a-h\) is the total remaining weight. If there are more matching knots than the floor bound at a fully counted level, the inequality gains at least another unit.

In an outer annulus take \(h=a-d>d\). The extra factor \(x-q\) in \(E_{q+1}\) has constant unit reduction after extracting its valuation \(d\); the leading term therefore has Gauss valuation \(B_h+d\) and reduced degree \(q/p^h=p^d\). The \(E_q\) correction has strictly higher valuation. At a tie with \(j<q\), the reduced degree counts knots in the depth-\(h\) class. It cannot be \(p^d\): that would beat \(\lfloor j/p^h\rfloor\) at a fully counted level and make the valuation strictly higher. Hence the reduction of the whole normalized polynomial has degree exactly \(p^d\).

In the central disk take \(u=0,h=a/2\). The extra \(x-q\) term now has valuation \(h\) and contributes one to the degree of the reduction. The \(q\) knots contribute exactly \(q/p^D\) there; a knot contributes degree one precisely if its distance valuation is at least \(h\), and integer-valued knots then require depth \(D\). All lower terms have reduced degree at most \(q/p^D\) and have no lower valuation, since \(a-h=h\). Thus the central reduced degree is \(p^{a-D}+1\).

For these root counts, reduced degree, not the number of distinct reduced roots, is the correct invariant. Factor the rescaled polynomial over an algebraic closure and take out a constant from each factor with a nonintegral root, leaving a factor with unit constant reduction. Gauss normalization and multiplicativity then show that each integral root contributes one to the reduced degree, even if several roots reduce to the same point. This also explains why trying to apply simple-root [Hensel lifting](https://kconrad.math.uconn.edu/blurbs/gradnumthy/hensel.pdf#page=1) uniformly to the nonunit annuli would be too strong. At each \(d<D\), the total number of roots is \(p^{a-d}-p^{a-d-1}\), which telescopes against the central count.

## A one-pair change attains the radii

Let \(E(x)=\prod_{i=-(q-1)/2}^{(q-1)/2}(x-i)\) and \(P_0=xE(x)\). For a nonzero knot \(u\), change just its opposite pair by setting
\[
       P_u(x)=\frac{P_0(x)}{x^2-u^2}(x^2-u^2+q).
\]
This is an even monic integer polynomial divisible by \(x^2\). The difference from \(P_0\) is \(q P_0/(x^2-u^2)\). At any residue class of depth \(\ell\le a\), removing the two knots loses at most one from the baseline count \(q/p^\ell\): if both removed knots were in the class, the class is zero modulo \(p^\ell\), and the extra factor \(x\) pays for one. Hence \(v_p(P_0(k)/(k^2-u^2))\ge V-a\), where the quotient means polynomial evaluation including at \(k=\pm u\). This proves saturation.

For \(v_p(u)=d<a/2\), a root \(\alpha\) of the new quadratic near \(u\) satisfies \(v_p(\alpha-u)=a-d\), because \((\alpha-u)(\alpha+u)=-q\) and \(v_p(\alpha+u)=d\). Such a root exists by lifting the square unit \(1-q/u^2\). At the finer disk of depth \(a-d+1\) centered at \(u\), the count falls by exactly one relative to \(P_0\). For odd \(a\ge3\) take \(u=p^D\); then \(v_p(u^2-q)=a\), so the two new roots have valuation exactly \(a/2\). For even \(a\), \(P_0\) already has central roots of valuation exactly \(a/2\). At \(a=1\) without the \(x^2\) restriction, \(P_0+q E(x)/x\) has its two central roots at depth \(1/2\) and remains saturated. In literal even-order port polynomials the \(x^2\) restriction holds, so their two central roots at \(a=1\) are exactly zero with multiplicity two.

For example at \(q=27\), the universal profile is eighteen simple unit roots, three roots in each of the two disks \(3+9\mathbb Z_3\) and \(-3+9\mathbb Z_3\) interpreted over an algebraic closure, and four roots in the central depth-\(3/2\) disk. Replacing the pair at \(\pm 3\) by roots of \(x^2+18\) moves them exactly two digits deep, not three. Independently, replacing \(\pm9\) by roots of \(x^2-54\) puts that pair exactly at fractional depth \(3/2\). Direct evaluation verified saturation for 1,540 integer ports on pair changes at \((p,a)=(3,1),(3,2),(3,3),(3,4),(5,2),(5,3)\) over \([-q,q)\), trying \(u=p^d\) with \(0\le d\le\min(\lceil a/2\rceil,a-1)\).

This complements the [unlabelled histogram result](riemann_factorial_quadratic_chart_histogram_kernel_20261211.md): the issue here is which *labelled* charts exist at all. Integer residue labels are canonical only down to an annulus-dependent cutoff, in the same methodological sense that the [Ferrers marked-plane quotient](https://github.com/eliottcassidy2000/math/commit/47a76d5f275973f09063300b0e83cb44536aa7fb) retains different local information from its rank marginal. The new tournament question starts at \(a\ge2\): does the literal odd-cycle expansion force a finer mesh than the sharp polynomial bound?
