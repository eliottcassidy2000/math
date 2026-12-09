# Consecutive power balances, parity-gated Moser counts, and the Pythagorean dilation rail

2026-12-09. **PROVED:** exact parity-defect reconstruction of both balance rows for every integral stride; nonexistence of a positive rational pivot for powers 3–26 at all lengths and for every fixed higher power beyond an explicit length; a uniform first-prime RH equivalence on the resulting Pythagorean dilation rail. The RH forward estimate uses RH, not an independent positivity proof.

Inheritance: [triangular balance towers](../../07-reflections/triangular-power-balance-towers-and-additive-square-bridges.md), [consecutive Euclid parameters and Pell centres](triangular_backbone_chanpak_20261116/BALANCE.md), [summand versus multiplicand growth](summand_multiplicand_growth_20261111/README.md), [the marked consecutive sum/product handoff](golden_105_210_pell_packing_20261204/CONSECUTIVE-SUM-PRODUCT.md), [the four-vertex cubic moment filter](rh_cubic_tournament_and_signed_square_hinge_20261209.md), and the [25/24 first-prime filter](rh_twenty_four_twenty_five_transfer_atlas_20261209.md). The bridges below are identities on explicitly marked counts, not claims that a sum read determines a product graph or an arithmetic zero.

## 1. From summands to the multiplicand

For \(n\ge1,\ d>0\) compare \(m-nd,\ldots,m\) with \(m+d,\ldots,m+nd\). Write \(S=n(n+1)\). The same surplus-one signed block reads
\[
 D_1(m)=m-dS,\qquad D_2(m)=m(m-2dS).
\]
Each reflected pair spends \(2jd\) in the first read and \(4mjd\) in the second. The central term is the only unmatched summand. Positive pivots are \(dS\) and \(2dS\); the \(m=0\) square balance is the trivial reflection, outside the positive problem. The square-block position is the linear block translated by \(dS\). Equivalently at the balanced linear pivot the signed quadratic defect is \(-d^2S^2\); translating by \(t\) adds exactly \(t^2\), since the signed first moment is zero and signed mass is one. This describes precisely what is kept and what changes between the readings.

The common linear sum is \(L_d=dS(2n+1)/2\), not \(dS(2n+1)\); the user's even table is right, and its following displayed formula is twice the table. The common square sum is
\[
 Q_d=d^2\frac{S(2n+1)}6(12S+1).
\]
At \(d=2\) the two successive rows of sums are \(6,30,84,180,330\) and \(100,1460,8120,28920,79420\). In the square block its unsquared total is \(4L_d\), while its unsquared signed difference is \(dS\). Equality of the squares does not erase the additive difference.

At \(d=1\) the complete linear blocks are \([n^2,(n+1)^2-1]\). The square blocks are the alternate triangular shells \([T_{2n},T_{2n+1}-1]\), leaving intervening gaps of \(2n+2\) bases. Dilating by \(d\) multiplies the linear values and square bases by \(d\), and the square total by \(d^2\); it does not give unmarked coverage between the dilated bases. The June note's exact side collision is unique across all four side comparisons: the square left side at \(n\) can equal a linear right side only at its matching length \(n+1\), then equality of starts is \((n-3)(n+1)=0\). Equal-length same-side comparisons have different starts; the square right side lies too far right to equal the only length-compatible linear left side. This gives \(21,22,23,24\) at \(d=1\) and \(42,44,46,48\) at \(d=2\).

**One triple encodes every row.** At \(m>0\) the square-block equality is equivalent to \(m=2dS\), which is equivalent to
\[
 ((2n+1)d)^2+m^2=(m+d)^2 .
\]
The first three rows therefore compress to \((3,4,5),(5,12,13),(7,24,25)\) at \(d=1\). This is an exact reversal of summand and multiplicand: the many paired square differences first give \(m^2=2mdS\); the single difference \((m+d)^2-m^2\) then gives the odd square. The ratio of the consecutive leg and hypotenuse is \(q_n=2S/(2S+1)\), explaining the \(4/5,12/13,24/25,40/41,60/61,\ldots\) rail.

## 2. A Moser gap restriction, and the exact parity-to-balance bridge

For \(m+2\) cyclically ordered points in generic position, the chord and crossing events are indexed by 2-subsets and 4-subsets. Adding chords counts one new region per chord plus one per crossing; each 4-subset makes one crossing. Thus the sum of the two families is [A055795](https://oeis.org/A055795) at index \(m+2\), i.e. the coefficient of \(x^m\) in \(G_1\). This description uses generic position, not a regular polygon with concurrent diagonals.

A marked \(q\)-subset of an ordered list has \(q+1\) nonnegative gaps, including the boundary gaps. Their sum is \(m+2-q\). Impose the following **literal restrictions on events**, for integral \(d\ge1\):
- for the 2-subsets, require two designated gaps to be \(0\bmod d\);
- for the 4-subsets, require three designated gaps to have residues \(0,0,d-1\bmod d\), leaving the other two unrestricted.

This counts
\[
 G_d(x)=\frac1{(1-x)(1-x^d)^2}
       +\frac{x^{d+1}}{(1-x)^2(1-x^d)^3}.
\]
The first numerator shift for crossings is the ordinary two-marker offset \(x^2\), plus \(x^{d-1}\) for the nonzero gap residue. Thus \(G_2\) is a literal parity-selected family of chord/crossing events, not \(G_1(x^2)\) or a claimed new planar arrangement whose total region count is smaller.

Write \(b_d(k,r)=[x^{d(k-1)+r}]G_d(x)\), \(k\ge1,\ 0\le r<d\). Then
\[
 b_d(k,r)=\binom{k+1}{2}+d\binom{k+1}{4}+r\binom{k+1}{3}.
\]
For a proof set \(y=x^d\) and replace each \(1/(1-x)\) with \((1+x+\cdots+x^{d-1})/(1-y)\). In the crossing term two unrestricted residues have sum \(r-1\) in \(r\) ways and \(r-1+d\) in \(d-r\) ways; the original \(x^{d+1}\) makes those respectively \(y,y^2\) in the \(r\)-section. Pascal's identity gives the displayed coefficient. The growth per raw index is \(m^4/(24d^3)\), so the step-two factor is indeed \(1/8\), but it comes from thinning **three** coordinates of the leading term, not from scaling its whole index.

For \(d=2\) let \(E_k=b_2(k,0),O_k=b_2(k,1)\). The exact difference is
\[
 \gamma_k=O_k-E_k=\binom{k+1}{3}.
\]
It is also a literal finite-set quotient: the even section has a 2-subset family and two copies of the 4-subsets of \([k+1]\). In the odd section one copy is instead the 4-subsets of \([k+2]\). The extra objects contain the new point; removing it gives the triples. In particular
\[
 U=\gamma_{n+1}-\gamma_n=\binom{n+1}{2},\qquad
 V=\gamma_n+\gamma_{n+1}=\sum_{j=1}^n j^2 .
\]
For \(V\), split the \(j\times j\) ordered pairs into \(a<b\) and \(b\le a\); the latter maps to the 2-subset \(\{b,a+1\}\) of \([j+1]\). The two Pascal stacks have the indicated sizes. The same bridge works with the difference of any two successive residue sections of \(G_d\) for \(d\ge2\).

**Thus the parity defect reconstructs both balance rows exactly:**
\[
 (m_1,m_2,L_d,Q_d)=
    (2dU,\ 4dU,\ 3dV,\ d^2(24U+1)V).
\]
The stride acts multiplicatively on rows, while a difference and a sum of neighboring residue-section defects recover the coordinates on which it acts. This is a literal summand/multiplicand bridge, rather than an analogy based on quartic growth. The affine stride on the balance need not equal the stride used to measure the parity defects.

The first two nontrivial coincidences of \(O_k\) with the square pivot \(m_2(k-1)\) at unit stride are the only ones on that alignment:
\[
 O_k-2(k-1)k=\frac{k(k-2)(k-3)(k+5)}{12}.
\]
The later values \(30,65,\ldots\) are not the later pivots \(24,40,\ldots\). The exact bridge is the **difference of residue sections**, not valuewise equality of the odd section with a pivot sequence.

## 3. Higher powers: an exclusion proof and a repair to the old unit-bracket guess

Let the exponent be an integer \(p\ge3\) and put \(x=m/d>0\). The positive pivot solves the monic integral polynomial
\[
 x^p-2\sum_{\substack{i\le p\\i\ {\rm odd}}}
        \binom pi x^{p-i}\sum_{j=1}^n j^i=0.
\]
After division by \(x^p\), the sum on the right is strictly decreasing from infinity to zero. The positive root is unique, exceeds \(pS\), and can be written \(x=pS+\delta\). Any rational root is integral by monicity; reduction modulo 2 makes it **even**, so a positive rational pivot would require a positive even integer \(\delta\).

The cubic moment gives a remarkably accurate correction. Write
\[
 d_p=\frac{(p-1)(p-2)}{12p}.
\]
From \(\sum j^3=S^2/4\), the root equation becomes
\[
 \delta=d_p(pS/x)^2+E,\qquad 0\le E\le\frac{p}{238(n+1)^2}.
\]
Indeed for odd \(i\ge5\), use \(\sum j^i\le n^{i-3}S^2/4,\ x\ge pS,\ \binom pi\le p^i/i!\). Each term in \(E\) is at most \(p/[2 i!(n+1)^{i-3}]\). The first such term is \(p/[240(n+1)^2]\), and the ratios along odd \(i\) are at most \(1/168\); their sum is bounded by the displayed convenient constant. Consequently \(\delta<p/11\) and
\[
 d_p-\frac{p}{66S}\le \delta\le d_p+\frac{p}{238(n+1)^2}.
\]
The lower bound uses \((1+t)^{-2}\ge1-2t\) with \(t=\delta/(pS)\).

Two consequences:
- **No positive rational pivot for \(3\le p\le26\), for any \(n\ge1\).** The upper bound is at most \(d_{26}+26/952<2\); an even positive integral displacement is impossible.
- **No positive rational pivot for any \(p\ge3\) once \(n\ge\lceil p/2\rceil\).** The distance from \(d_p\) to the integers is at least \(1/(12p)\): its numerator is \(2\bmod p\), so \(d_p\) is not an integer. The error bound is no greater than \(p/(66S)\le4/(66p)<1/(12p)\).

For \(p=3\) the exact equation is \(x^2(x-3S)=S^2/2\); it puts the positive pivot less than \(1/18\) above \(3S\). For \(p=4\) it is \(x^2(x-4S)=2S^2\) after removing the zero root; the shift is less than \(1/8\). The old upper bound by \(pS+1\) is valid for \(3\le p\le14\) by the displayed estimate, but not universally. At \(p=15,n=3\) substituting \(181=pS+1\) gives a negative defect, so the positive root is above 181. This refutes only the universal unit bracket, not the observed absence of a new integral row. An arbitrary rational affine shift does not bypass any of the rational-pivot exclusions. In particular at stride two the positive linear and square pivots are even, so a consecutive **odd** row of the same shape cannot balance either power. The unresolved range left by these bounds is \(p\ge27,\ 1\le n<p/2\); no all-power classification is implied.

## 4. The whole Pythagorean rail has uniform phase-free RH filters

This is an extension of the inherited 25/24 argument, not an identification of Pythagorean angles with zeta phases. Put \(b=2n(n+1)\), \(q=b/(b+1)\), \(\alpha=1/q\), \(N=b/2=n(n+1)\). For normalized first-prime area \(F(Y)=Y^{-2}\sum_{p\le Y}(Y-p)\log p\), set
\[
 G(Y)=\sum_{j=0}^{N-1}w_j\,[F(q^jY)-F(q^{j+1}Y)],\qquad
 w_j=q^{\alpha j}/\sum_{i=0}^{N-1}q^{\alpha i}.
\]
For **each fixed** \(n\ge1\), RH is equivalent to eventual \(G(p)\ge0\) at all primes \(p\), read at \(X=q p\). There are \(n(n+1)\) secants and one more scale. This is a uniform recipe for every member of the rail, not a common cutoff for all \(n\).

The inherited concavity and Landau converse are unchanged: the interior area coefficients after telescoping are negative, leaving only primes \(Y=p\) as upward knots of \(Y^2G(Y)\). The extra Mellin factors are \(1-q^z\) and the finite geometric sum in \(q^{\alpha+z}\); they cancel the real pole at \(z=0\) and do not screen any pole in \(-1/2<\Re z<0\). It remains to give one uniform, phase-free forward inequality. In the notation of the inherited bound put \(h=\log(1+1/b),\ a=e^{h/2},\ v=e^{-(\alpha-1/2)h},\ L=(a-1)/(1-v),\ R=\max(L,\sqrt{a/v})\). Then
\[
 L\ge\frac1{2\alpha-1}\ge\frac23,\qquad
 R=\sqrt{a/v}=e^{\alpha h/2}<1.15,\qquad
 v^N\le e^{-1/4}.
\]
For the equality for \(R\), take the ratio of the two hyperbolic sines with arguments \(h/4\) and \((\alpha-1/2)h/2\); the second is larger. For the last bound use \(h\ge1/(b+1)\). On RH the square bias in the first-prime expansion is \(2/3\) and the absolute zero budget is \(C<.0462\). The bracket in the inherited normalized lower bound is therefore at least
\[
 \frac49(1-e^{-1/4})-.0462(1.15)(1+e^{-1/4})>.0038.
\]
The omitted prefactor is \((1-q^\alpha)/(1-q^{\alpha N})>0\); for fixed \(n\) the remainder is \(o(1)\) in the \(Y^{1/2}\)-normalized read. At \(n=3\) the prior specialized seven-secant proof remains sharper. The new point is that the summand balance supplies an infinite exact dilation family with a prime-only criterion and no low-zero input for its conditional forward estimate.
