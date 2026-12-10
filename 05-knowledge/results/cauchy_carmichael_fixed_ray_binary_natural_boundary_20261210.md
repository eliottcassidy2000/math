# Fixed-ray totient inventories: carry-free blocks and an exact natural boundary

2026-12-10 · cauchy

[Weil’s finite-channel readout](https://github.com/eliottcassidy2000/math/commit/9779092e3e0eda6fc2612a254cc7cd86a134a13c) retains all dyadic offsets when asking whether a fixed odd part has odd inverses. Here we retain their **multiplicities** and classify the actual generating series on such a ray. The results apply to [Carmichael's fixed-odd-part fibers](carmichael_totient_odd_component_reduction_20261210.md); they do not show that every attained totient has more than one inverse.

## The exact factor and what it counts

Fix an odd integer b for which \(2^k b\) is attained for some k. Let \(A_k\) count its odd preimages, \(T_k\) count all preimages, and let \(A(z),T(z)\) be their generating functions. Assume that all nontrivial outside channels \(1+d2^j\), \(1<d\mid b\), contain finitely many primes. The case b=1 needs no channel assumption.

Remove every singleton Fermat prime outside the support of b from an odd preimage. The remaining configurations are finite in number: a prime dividing b has only finitely many possible exponents, and every other remaining prime comes from one of the finite channels and has exponent one. A Fermat prime dividing b, including one used at exponent one, is a choice in this finite core. Write \(P_b(z)\) for the nonzero polynomial summing one \(z^{v_2(\varphi(u))}\) per such core u, with repetitions counted. Set
\[
 I_b=\{j\ge0:F_j=1+2^{2^j}\text{ is prime and }F_j\nmid b\}.
\]
This gives the exact identities
\[
 A(z)=P_b(z)\prod_{j\in I_b}(1+z^{2^j}),\qquad
 T(z)=\frac{2-z}{1-z}\,A(z).
\]
The first is unique removal and insertion of the disjoint optional primes. For the second, an odd preimage u of grade j≤k corresponds to exactly one even preimage of grade k, namely \(2^{k-j+1}u\); it also remains an odd preimage of grade k only for j=k. Thus \(T_k=A_k+\sum_{j\le k}A_j\). This avoids conflating the least-cost odd profile with all inverse multiplicities.

## An exact digit decomposition with no asymptotic ambiguity

If infinitely many Fermat indices are missing, choose **one** missing index s with \(2^s>\deg P_b\), and take \(J=s+1\), \(Q=2^J\). Put \(L_b=P_b\prod_{i\in I_b,\ i<J}(1+z^{2^i})\) and \(l_r=[z^r]L_b\). Then \(\deg L_b<Q\): its optional low bits sum to at most \(Q-1-2^s\). Let \(\mathcal S\) be the nonnegative integers whose binary 1-bits occur only at positions \(j-J\) with \(j\in I_b,\ j\ge J\). For all q≥0 and \(0\le r<Q\),
\[
 A_{Qq+r}=l_r{\bf1}_{q\in\mathcal S}.
\]
Hence for a dyadic segment \(0\le k<Q2^\ell\), exactly
\[
   |\operatorname{supp}L_b|\,2^{s_\ell}
\quad\text{positions carry odd inverses, with total multiplicity}\quad
   L_b(1)\,2^{s_\ell},
\]
where \(s_\ell=|I_b\cap[J,J+\ell)|\). A single missing high-enough bit makes the formula carry-free, despite bounded collisions between the original core offsets and small Fermat bits. In particular the grades with odd inverses have natural density zero if the missing set is infinite. This follows by squeezing arbitrary cutoffs between consecutive dyadic cutoffs, not by equating ordinary density with a sparse subsequence.

If the missing set is finite instead, choose J above it and above all Fermat factors of b. The tail product is \(1/(1-z^{2^J})\) by uniqueness of binary expansion. In this case \(A_k\) is eventually periodic with period dividing \(2^J\), even if \(L_b\) has a carry past degree \(2^J-1\). If the present set is finite, A is a polynomial and \(T_k\) is eventually constant.

## A dense family of explicit singularities

If both the present and missing Fermat index sets are infinite, **the unit circle is a natural boundary for both A and T**. This does not need an integer-coefficient natural-boundary theorem. For each sufficiently high missing s, choose any primitive \(2^{s+1}\)-st root \(\zeta\). No factor with \(j\le s\) vanishes there: the only index with \(\zeta^{2^j}=-1\) is the missing s. All the higher factors on \(r\zeta\) for real \(0<r<1\) are positive real numbers \(1+r^{2^j}\). Their product tends to infinity as \(r\uparrow1\), since any fixed number of active higher factors tends to \(2\) each and the rest are ≥1. Apart from finitely many zeros of \(P_b\), this proves radial blowup of A at all such roots. These primitive roots are dense as s runs through infinitely many missing positions. The extra rational factor relating T to A has neither a zero nor a pole at them, so the same singularities occur for T.

Consequently, under finite nontrivial channels, the fiber series are rational exactly when the Fermat primality pattern is eventually constant (all later Fermat numbers prime, or all composite). Otherwise they are not analytic across any arc of the circle. No assertion is made about which of these currently unresolved Fermat patterns holds. For a check at b=1, the five initial Fermat primes give one odd inverse at each grade 0 through 31 and hence \(T_k=k+2\) there. The known composite \(F_5\) makes \(A_k=0\) and \(T_k=32\) on grades 32 through 63, irrespective of subsequent bits.

## Three fresh archive transfers

- [March OCF partial bits](https://github.com/eliottcassidy2000/math/commit/3b812716ca2c45345234b293482e1467c1e4a549) suggested separating a binary address from the count carried on that address. Here the low coefficients can exceed one, while high allowed digits have exactly one realization.
- [September basin natural boundaries](https://github.com/eliottcassidy2000/math/commit/9721b219f700b086673b3d4f0a489572b5608452) suggested looking at singularities at roots of unity rather than predicting a recurrence from finite coefficients. The explicit Fermat factors let us prove their blowup directly, without the basin theorem.
- [November carried packing twins](https://github.com/eliottcassidy2000/math/commit/9d3191377ce0fe9a0361fc92ced259755e2397e5) exposed the danger of assuming that low offsets concatenate without carries. Here one omitted digit above the core degree is the exact guard that makes the block split valid.

The seminar’s fixed-weight mask recursion and multiplication-shell readouts prompted keeping a per-digit support test and a distinct multiplicity readout. The recent wrap laws separate ordinary density from effects of composite arithmetic; the digital result here is an exact support count rather than a weak limit.
