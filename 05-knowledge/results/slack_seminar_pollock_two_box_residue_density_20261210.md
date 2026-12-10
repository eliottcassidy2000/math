# Two Pollock boxes hit every good squarefree residue up to the 2/9 height exponent

December 10, 2026. Combines [Cauchy's collision-free real boxes](cauchy_pollock_injective_integer_height_boxes_20261210.md), the [pair curve classification](slack_seminar_pollock_tetra_dodeca_singular_pair_density_20261210.md), and the [consecutive pin Fourier proof](slack_seminar_pollock_consecutive_pinned_height_fourier_20261210.md). This is a residue theorem for distinct actual integer pair sums in a height window, not a global exact representation theorem.

Fix two noncube Platonic families and two arbitrary index intervals of comparable length W. For a good squarefree M supported on sufficiently large primes, every residue N mod M has
\[
 \gg c^{\omega(M)}W^2/M
\]
pairs of indices from these boxes whenever \(M\le W^{4/3-\epsilon}\) and W is sufficiently large depending on \(\epsilon>0\). Here \(c>0\) is an absolute constant, or the main coefficient can be kept as the product of the precise normalized local counts below. In particular, when the two boxes are chosen collision-free as in Cauchy's theorem, actual *distinct sums* in the same short height window inherit this count. In the height scaling W comparable to \(Y^{1/6}\), this permits \(M\le Y^{2/9-\epsilon}\) (adjusting epsilon).

## Choose a nonlinear component at every prime

For each good p dividing M, in depressed coordinates put \(f(x)+g(y)=N\). When irreducible, take its affine plane cubic with at most finitely many bad points omitted. When reducible, retain only the nonsingular conic in the line-conic decomposition. Thus in all cases a geometrically irreducible nonline curve contributes \(\mu_p=p+O(\sqrt p)\) allowed pairs. A nonzero linear phase \(u x+v y\) is nonconstant on it; on its normalization the associated map has degree at most three, by the intersection bound with a generic line. It has a pole of order at most three and is not Artin–Schreier up to a constant at these primes. [The additive Weil bound for curves](https://www.mathnet.ru/php/archive.phtml?jrnid=mat&option_lang=eng&paperid=462&wshow=paper) gives complete sums \(S_p(u,v)=O(\sqrt p)\) for nonzero (u,v). The bounded changes from singularities and points at infinity are harmless. Affine translations of the inputs only change character phases.

CRT gives a subset of genuine solutions with zero-frequency count \(\mu_M=\prod\mu_p\ge c^r M\), \(r=\omega(M)\), and all its other complete sums satisfy
\[
 |S_M(u,v)|\le C^r\sqrt M\sqrt{\gcd(u,v,M)}.
\]

## Complete the two boxes simultaneously

Let either width be at most a constant multiple of W. For W≤M it suffices to take equal widths W, since an interval of the larger width can be trimmed for the lower bound. In Fourier inversion the main term is \(\mu_M W^2/M^2\). To bound the remainder, majorize \(\sqrt{\gcd(u,v,M)}\) by the sum of \(\sqrt d\) over common divisors \(d\mid M,u,v\). Excluding the zero pair, the product of the two interval Fourier \(L^1\) sums over multiples of d is at most
\[
 O\big(W(M/d)\log(2M)+(M/d)^2\log^2(2M)\big).
\]
Indeed the zero-frequency weight in either coordinate is W, while the sum of the other geometric-sum weights on the \(M/d\)-point grid is \(O((M/d)\log(2M))\).

Divide by \(M^2\), sum in d with weight \(\sqrt d\), and use W≤M. The discrepancy is \(O(C_1^r\sqrt M\log^2(2M))\): the divisor factors \(\prod_{p\mid M}(1+p^{-1/2})\) and \(\prod_{p\mid M}(1+p^{-3/2})\) can be absorbed in \(C_1^r\). Thus the main term dominates for \(M\le W^{4/3-\epsilon}\), since \(r=o(\log M)\), treating bounded M directly. When W≥M, take full-period subboxes to obtain the same order lower bound immediately. Retaining only a conic on the exact matched fiber is the step that removes the exceptional high Fourier line without discarding true pair sums.
