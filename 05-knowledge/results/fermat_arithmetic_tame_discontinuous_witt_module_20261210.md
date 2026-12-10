# The universal tame quotient seen by discontinuous Witt characters

For fixed odd \(p\), let \(A_{\rm tame}=\prod_{q:\,d_q>0}\mathbf Z/p^{d_q}\) with \(d_q=v_p(q-1)\). The profinite product topology and the linear topology with neighborhoods \(p^nA_{\rm tame}\) are different. By the [dual arithmetic Witt criterion](fermat_actual_habiro_arithmetic_witt_height_extension_20261210.md), scalar towers with witnesses at every finite level pull back from additive \(\mathbf Z_p\)-valued arithmetic characters, not necessarily profinite-continuous. This note identifies their entire ambient tame module.

Define
\[
 D_{\rm tail}=\{x:\;\forall n\ \exists M\ \forall q\text{ with }d_q>M,\quad
                         x_q\in p^n(\mathbf Z/p^{d_q})\}.
\]
Then \(D_{\rm tail}\) is exactly the **linear \(p\)-adic closure of the bounded-order torsion** of \(A_{\rm tame}\). The quotient \(Q=A_{\rm tame}/D_{\rm tail}\) is \(p\)-adically complete, separated and torsion-free, and is the maximal quotient detected by algebraic \(\mathbf Z_p\)-valued characters:
\[
 \operatorname{Hom}_{\rm add}(A_{\rm tame},\mathbf Z_p)
   =\operatorname{Hom}_{\mathbf Z_p}(Q,\mathbf Z_p),\qquad
 \bigcap_F\ker F=D_{\rm tail}.
\]
It is noncanonically a \(p\)-completed free \(\mathbf Z_p\)-module on continuum many directions. Consequently there are \(2^{2^{\aleph_0}}\) distinct algebraic tame Witt characters, although only the zero one is profinite-continuous. This is a statement about the arithmetic ambient group, not the cardinality or height of the actual scalar image.

## The closure, and why it gives a free completed module

If \(x\) agrees modulo \(p^n A_{\rm tame}\) with an element killed by \(p^m\), then, for \(d_q\ge m+n\), that approximating coordinate is divisible by \(p^{d_q-m}\), hence by \(p^n\). Conversely, if the defining tail condition holds at precision \(n\), keep \(x\) at the coordinates with \(d_q\le M\) and replace the rest with zero. The result is killed by \(p^M\) and agrees modulo \(p^n\). This proves the closure assertion; no finiteness of the set of primes of any one depth is required.

The ambient group is complete and separated in its linear \(p\)-adic topology, because reduction modulo \(p^n\) and inverse limits commute with the product of the finite factors. Quotienting by a closed submodule is again complete: lift a compatible sequence of residue classes successively, subtracting an element of the submodule at each step to make consecutive representatives differ by \(p^n\) in the ambient group. Completeness gives a limit; the submodule's closedness gives separatedness. Also \(p x\in D_{\rm tail}\) implies \(x\in D_{\rm tail}\): apply the tail condition for \(p x\) with precision \(n+1\) and restrict to depths at least \(n+1\). At those depths the coordinate implication \(p x_q\in p^{n+1}\Rightarrow x_q\in p^n\) holds. This proves torsion-freeness.

Modulo \(p\) the quotient is explicitly
\[
 Q/pQ \;=\;
 \frac{\prod_{q:d_q>0}\mathbf F_p}
      {\{\text{functions supported on primes of bounded depth}\}} .
\]
The denominator is exactly the image of \(D_{\rm tail}\), by the precision-one condition in one direction and lifting any bounded-depth function by bounded-order torsion in the other. This vector space has cardinality at most the continuum, since the primes are countable. Choose one prime from each of infinitely many strictly increasing depths, possible by Dirichlet's theorem. On that subset, bounded depth means finite support. Extending by zero embeds \(\mathbf F_p^{\mathbf N}/\mathbf F_p^{(\mathbf N)}\), which has cardinality continuum because all its cosets in the product are countable. An infinite vector space over a finite field has cardinality equal to its basis size. Thus \(Q/pQ\) has dimension continuum. Lift its basis and successively expand each element one \(p\)-adic digit at a time, as for the [stable scalar module](fermat_actual_habiro_stable_witt_module_20261210.md). This identifies \(Q\) with the \(p\)-completed direct sum on that basis.

## The exact continuity threshold

Every additive map to \(\mathbf Z_p\) sends \(p^n\)-multiples to \(p^n\)-multiples and kills bounded-order torsion, so it kills \(D_{\rm tail}\). Conversely arbitrary values in \(\mathbf Z_p\) on the lifted basis above extend uniquely: at each precision only finitely many coefficients of an element are nonzero. In particular the coordinate functionals separate \(Q\), proving the exact annihilator and cardinality.

If an algebraic tame character is nonzero, its values have a finite minimum \(p\)-adic valuation \(h\). Its mod-\(p^n\) character on \(A_{\rm tame}\) is profinite-continuous **exactly** for \(n\le h\), when it is zero. Indeed it kills all finitely supported elements, which are profinite-dense, so if its finite reduction is continuous it must vanish. In particular any noncyclotomic levelwise arithmetic scalar tower, if it exists, must rely at some precision on a continuous witness that agrees with the algebraic extension on the scalar image but not on the entire arithmetic group. The exact continuity threshold explains why the finite witnesses cannot simply be made to converge globally in the continuous character space.
