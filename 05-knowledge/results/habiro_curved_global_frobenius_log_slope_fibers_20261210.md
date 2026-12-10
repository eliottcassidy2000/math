# The global scalar slope fibers of the mixed-characteristic curved log complex

December 10, 2026. The [mixed-characteristic curved lift](habiro_curved_support_mixed_characteristic_lift_20261210.md) has a coefficientwise log de Rham complex, and the [first invisible Frobenius-fixed class](absolute_habiro_curved_mixed_characteristic_lift_phantom_derham_20261210.md) lies on one negative ray. Here we compute the **global** ordinary cochain fibers of \(\Phi^*-p^s\), simultaneously on all rays, for every integer \(s\) after inverting \(p\). This is not a separated, syntomic, or actual analytic Habiro comparison.

Use \(D^\bullet=\widetilde R[1/p]\otimes_{\mathbb Q_p}\bigwedge^\bullet L\), with \(L=\mathbb Q_p\,d\log u\oplus\mathbb Q_p\,d\log t\). The differential at exponent \(e=(a,b)\) is wedge with \(e^\flat=a\,d\log u+b\,d\log t\). The undivided pullback \(\Phi^*\) is \(p^i\Phi\) on degree \(i\), so it commutes with the differential. Let \(P_+\) and \(P_-\) be the spaces of admissible coefficient families on the positive and negative primitive exponents, respectively, with bounded common \(p\)-denominator. Here primitive means \(e\notin p\mathbb Z^2\), and signs are lexicographic with the \(u\)-exponent first. Put \(P_\pm^\perp\) for admissible families with coefficient at \(e\) in \(L/\mathbb Q_p e^\flat\); the support and denominator condition can be read in any complementary coordinates obtained using a unit entry of \(e\).

Write \(D_s=\operatorname{fib}(\Phi^*-p^s:D^\bullet\to D^\bullet)\) in cohomological grading. All unlisted cohomology groups vanish:
\[
\begin{array}{c|ccc}
s&H^0(D_s)&H^1(D_s)&H^2(D_s)\quad;\quad H^3(D_s)\\ \hline
0&\mathbb Q_p&\mathbb Q_p\oplus P_-&0\quad;\quad0\\
1&0&L\oplus P_+&L\oplus P_-^\perp\quad;\quad0\\
2&0&0&\bigwedge^2L\oplus P_+^\perp\quad;\quad\bigwedge^2L .
\end{array}
\]
For \(s<0\) or \(s>2\) the fiber is acyclic. In degree one of the log complex itself, the entire \(\Phi^*=1\) eigenspace is \(P_-\), not merely the span of finitely supported rays.

## The coefficient quotient below, at, and above the diagonal

On nonconstant monomials let \(S\) divide exponents by \(p\) if both coordinates are divisible by \(p\), and discard them otherwise. This is continuous on the integral ring by the residue/de-dilation estimates; \(S\Phi=1\) and \(1-\Phi S\) projects to primitive exponents. For an integer \(d>0\), \(\Phi-p^d\) is injective since
\[
 S(\Phi-p^d)=1-p^d S
\]
has the convergent inverse \(\sum_{j\ge0}p^{dj}S^j\). The split coefficient quotient is the primitive projection
\[
 (1-\Phi S)(1-p^dS)^{-1};
\]
indeed for \(Y=(1-p^dS)^{-1}Sx\) the difference \(x-(\Phi-p^d)Y\) is this projection. Its primitive coefficient at \(e\) is \(\sum_{j\ge0}p^{dj}x_{p^j e}\), admissible since at each finite precision only finitely many shifts survive.

At \(d=0\) the coefficient projection is instead the **negative** primitive orbit sum, with zero kernel on the nonconstant sector. The [length-one orbit argument](fermat_habiro_curved_artin_schreier_primitive_orbits_20261210.md) applies verbatim over each \(\mathbb Z/p^N\): the negative orbits are finite modulo that precision, the positive geometric sum converges in support, and the negative tail formulas commute with reduction. Passing to the limit gives the integral projection and actual preimages, not just a dense image; then invert \(p\). For \(d<0\), the scalar multiple \(p^{-d}\Phi-1\) is invertible by a \(p\)-adically convergent geometric sum.

## Differential of the quotient complex

Separate the constant exponent, whose differential is zero. In degree \(i\) its multiplier is \(p^i-p^s\), so it contributes \(\bigwedge^sL\) in degrees \(s\) and \(s+1\) if \(0\le s\le2\), and nothing otherwise.

On the nonconstant sector the cochain map is termwise injective. Its fiber is therefore its cokernel complex shifted by \([-1]\). This quotient keeps all primitive rays in degrees \(i<s\), only negative rays in degree \(s\), and nothing above \(s\). The induced differential at a surviving primitive ray is wedge with \(e^\flat\): the wedge multiplier \(p^j e^\flat\) on \(p^j e\) cancels the one-step drop in the exponent of the quotient weight,
\[
 p^{(s-(i+1))j}p^j=p^{(s-i)j}.
\]
The degree-\(s\) transition uses the unweighted sum and then drops positive rays, as claimed. The full two-direction Koszul complex on a primitive ray is exact by contraction with a coordinate of \(e\) that is a \(p\)-adic unit. Those contractions act uniformly on admissible families, so this is also exact across the entire infinite support. Reading the truncated positive and negative complexes gives the table.

For example at \(s=0\) the cohomology exact sequence identifies the negative primitive summand in \(H^1(D_0)\) with the fixed log \(H^1\) classes. A representative for \(a=(a_e)\in P_-\) is
\[
 \omega_a=\sum_{e\ {\rm primitive}<0}\sum_{j\ge0}a_e p^j\,m_{p^j e}\,e^\flat .
\]
The series belongs to the complex since only finitely many \(j\) survive at each precision, and \(\Phi^*\omega_a-\omega_a=-d(\sum_e a_e m_e)\). It is exact modulo every precision after choosing a common integral multiple. Conversely the displayed fiber computation shows that these representatives exhaust the fixed log \(H^1\), accounting for arbitrary admissible transverse families as well as the example on \(u^{-1}\).
