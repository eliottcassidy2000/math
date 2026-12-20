# Individual guard scales halve the sharp wheel-span exponent

The [seven-site strict guard](https://github.com/eliottcassidy2000/math/commit/1e9055201124eaad661b68f31dc8b41569fdf492) has optimal span \(\Theta(R\log^7R)\) if only translated. Allow each guard its own positive integer dilation, keep the copies disjoint, and insist on full-union admissibility as before. The optimal span drops to
\[
 \boxed{\ \Theta\bigl(R(\log(2R))^{7/2}\bigr)\ } .
\]
The new degree of freedom is the scale of each local guard, not a larger common primorial. This is an unconditional wheel construction; realizing all masks as actual consecutive primes still requires a prime-tuple hypothesis.

More generally a fixed guard with \(m\ge3\) physical sites whose two local words have the same marked boundaries has sharp order \(R(\log(2R))^{m/2}\) in the disjoint translate-and-dilate class constructed below. Apply it to \(A=\{0,2,6,7,9,10,12\}\). The two words \((2,4,1,3,2)\) and \((2,4,3,1,2)\) are strict two-fold switches, and multiplying both words by the same local scale preserves all folds and marked endpoints. Different guards can use different scales because the exterior is the same in both choices of that guard.

## Omit residues first, and use a translation-and-scale block

Write \(A\) for the fixed pattern, translated to have minimum zero, and let \(P_0>2m+\max A\) be fixed. Choose independently a uniform omitted residue \(b_p\bmod p\) for each \(P_0<p\le mR\). All smaller primes will be handled at the end by a fixed common dilation. A candidate \(a+dA\) survives if none of its sites hits any chosen \(b_p\).

Take blocks of length \(L\asymp(\log R)^{m/2}\) with positive gaps between blocks. In a given block take \(a\) from its first half and \(1\le d\le L/(2\max A)\), retaining \(\asymp L^2\) distinct placements wholly in that block. Let \(Y\) count the surviving placements there. Each placement survives with probability at least \(\prod_{P_0<p\le mR}(1-m/p)\gg(\log R)^{-m}\), so \(\mathbb E Y\gg1\). We show \(\mathbb E Y^2\ll1\) uniformly in the block and \(R\); a positive proportion of the blocks survive in some common realization of the omitted residues.

### The collision-factor bound

If a fixed candidate union has \(u\) distinct physical sites, where \(m\le u\le2m\), its survival probability is at most
\[
 C(\log R)^{-u}\prod_{i<j} G(|x_i-x_j|),\qquad
 G(n)=\prod_{\substack{p\mid n\\p>P_0}}(1+C_m/p).
\]
Indeed at primes not dividing a site difference the baseline is \(1-u/p\), and at a collision prime the factor can increase by at most \(1+O_m(1/p)\). For every fixed positive integer \(b\), \(\sum_{n\le L}G(n)^b\ll_{b,m} L\): expand the multiplicative function as a divisor sum of nonnegative coefficients supported on squarefree integers, with coefficient \(O_{b,m}(1/p)\) at \(p\), and use convergence after dividing by \(p\).

For pairs of disjoint candidate placements in one block, each of the finitely many differences is a nonzero fixed linear form in the four integral parameters, of magnitude \(O_A(L)\). For each prescribed value there are \(O_A(L^3)\) parameter choices, by solving in any coordinate with nonzero coefficient. Hence each collision factor has bounded moments on average, and Hölder bounds the sum of their products by \(O_A(L^4)\). Disjoint pairs contribute \(O(L^4/\log^{2m}R)=O(1)\). The same argument with two parameters treats the diagonal, giving \(O(L^2/\log^mR)=O(1)\).

For distinct placements sharing exactly one site there are \(O_A(L^3)\) pairs. Sharing at least two sites imposes two independent linear equalities, giving \(O_A(L^2)\) pairs; independence follows by subtracting the equations for two different marked indices. Distinct placements cannot share all \(m\) sites since the minimum and maximum determine \(a,d\). For the overlapping pairs one can simply ignore primes up to \(O_A(L)\). At the larger primes the union has its full physical size, so the contribution from one shared site is
\(O(L^3(\log L/\log R)^{2m-1})=o(1)\), and from two or more but not all it is at most \(O(L^2(\log L/\log R)^{m+1})=o(1)\). The first estimate uses \(m>2\). This completes the second-moment bound.

Cauchy–Schwarz now gives \(\Pr(Y>0)\gg_A1\). Take \(C_A R\) separated blocks. By linearity, some one set of omitted residues leaves at least \(R\) successful blocks, even though the block events need not be independent. Keep one guard in each. A fixed dilation by \(\prod_{p\le P_0}p\) handles the remaining small primes. At primes larger than \(mR\), the union has too few sites to cover. This yields \(O_A(R(\log R)^{m/2})\) full-union admissible span.

## Converse for disjoint copies with variable scales

If \(R\) such guards fit in span \(H\), their intervals have total length at most \(H\). Therefore at least \(R/2\) of them have scale \(d\le D=O_A(H/R)\). Fix an omitted residue \(b_p\) at each prime for the entire union. At any fixed scale \(d\), ignore primes dividing \(d\) and the fixed small-prime exceptions. Each remaining prime forbids exactly \(m\) translation classes.

The [fixed-guard Selberg upper sieve](https://github.com/eliottcassidy2000/math/commit/eeda933f836b5e66aa87dee70591a928d42a8d01), or [the explicit Selberg sieve formula](https://wiki.epfl.ch/tan-tnt/documents/TNT%202014-2015/Maynard_Chap_4.pdf), bounds possible starts at this scale by
\[
 \ll_A H G_0(d)/(\log H)^m+H^{1/2},
 \qquad G_0(d)=\prod_{\substack{p\mid d\\p>P_0}}(1-m/p)^{-1}.
\]
The constants are uniform in \(d\): in the sieve denominator omit the prime factors of \(d\) from the Euler product, losing at most \(G_0(d)\); the same bounded-log-product mass argument works uniformly for the remaining primes. The arithmetic remainder is unchanged in size. Since \(G_0\) has bounded mean by the same squarefree-divisor expansion, summing over \(d\le D\) gives \(R\ll_A HD/(\log H)^m\). The \(D H^{1/2}\) error is smaller than that bound. Insert \(D=O_A(H/R)\), and use \(\log H\gg\log R\) to obtain the matching lower bound.

This is a genuine change of the sieve dimension relevant to **span**, not of the number of forbidden classes for each named scale. The [rooted tournament fibers](https://github.com/eliottcassidy2000/math/commit/d10cf4dd6a0311427b4c003cb04651655e4ebc95) distinguish the seven physical marks from the extra scale coordinate; the [wired tensor overlap comparison](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) motivates keeping the one-site and two-site intersection ranks separate; and the [named Collatz dyadic fibers](https://github.com/eliottcassidy2000/math/commit/002fabd78610fec1e75a085772203577752685c) suggest fixing the scale before the converse sieve and summing it only afterwards.
