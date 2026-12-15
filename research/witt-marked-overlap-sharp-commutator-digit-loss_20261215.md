# Exact semilinear overlap defects cannot hide their commutator indefinitely

In the [marked Witt-overlap digit gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/06e6ea0ce2b6e4e569b9029e5fe0baa0845c88aa/sources/heraclitus-witt-frame-marked-frobenius-overlap-digit-gate-20261215.md), exact commutation turns a shallow overlap agreement into equality. It is possible to remove the exact-commutation assumption **if the goal is a sharp precision estimate instead of unconditional gluing**. Exact individual orders are still required.

Let \(R/R_0\) be a cyclic unramified extension of complete mixed-characteristic DVRs with finite residue fields, let \(\sigma\) generate its group of order \(h\), and normalize \(v(\pi)=1\) for a uniformizer \(\pi\) of \(R_0\). Put \(e=v(p)\). Let \(U,V\) be two marked \(\sigma\)-semilinear automorphisms of the same free \(R\)-lattice, satisfying \(U^h=V^h=1\). For an \(R\)-linear matrix \(M\), write \(v(M-I)\) for the least entry valuation, with infinity for \(M=I\). Suppose \(U\ne V\) and their overlap defect has depth \(k=v(VU^{-1}-I)>e/(p-1)\). Then the commutator has finite depth \(j\) and
\[
 k\ \le\ j=v(UVU^{-1}V^{-1}-I)\ \le\ k+e\,v_p(h).
\]
Over a Witt ring \(e=1\), the hypothesis is agreement modulo \(p\) at odd \(p\), or modulo 4 at \(p=2\). In a tame order \(p\nmid h\), **the first nonzero commutator digit is at exactly the first nonzero overlap-defect digit**. At wild \(h\) it can lag by exactly the marked \(p\)-part of the overlap order, but no more.

## Exact norm product and one power-depth calculation

Put \(C=VU^{-1}\), and let \(\alpha(M)=UMU^{-1}\) on linear matrices. Its semilinear conjugation preserves all integral congruence ideals. We have
\[
 V^h=(CU)^h=C\alpha(C)\cdots\alpha^{h-1}(C),\qquad
 UVU^{-1}V^{-1}=\alpha(C)C^{-1}.
\]
Thus if the commutator is the identity modulo \(\pi^j\), every factor \(\alpha^i(C)\) is congruent to \(C\bmod\pi^j\). The exact norm identity gives \(C^h\equiv I\bmod\pi^j\). On the other hand, for \(C=I+X\) with \(v(X)=k>e/(p-1)\), expansion gives \(v(C^p-I)=k+e\): the term \(pX\) strictly dominates every middle term and \(X^p\). If an exponent is prime to \(p\), its linear term instead has valuation \(k\), and higher terms are strictly deeper. Iteration proves \(v(C^h-I)=k+e v_p(h)\), yielding the upper bound. The lower follows since \(\alpha(C)\) and \(C\) each agree with \(I\) through depth \(k\). This also shows that an exactly commuting pair is equal once it meets the shallow depth threshold.

## Sharp wild examples, with determinant one

For \(h>1\) and \(p\mid h\), put \(b=v_p(h)\). Choose \(z\in R\) with trace \(-h/\pi^{eb}\) to \(R_0\). Such an integral \(z\) exists: residue trace is a nonzero map for the separable residue extension, hence surjects, and a unit trace value can be scaled by an element of \(R_0\). As that trace is a unit, \(\sigma(z)-z\) is a unit; otherwise the residue of \(z\) would lie in the base field and have trace \(h\bar z=0\). Set \(c=1+\pi^{eb}z\). Its trace vanishes, it is a unit, and \(v(\sigma(c)-c)=eb\).

On rank two take \(U=\sigma\) and \(V=(I+\pi^k c E_{12})\sigma\). Products of unipotents in this one entry add their coefficients, so the trace-zero condition gives \(V^h=1\) exactly; its coefficient matrix has determinant one. The defect depth is \(k\), and the commutator depth is exactly \(k+eb\). Thus even two exact individual actions can agree to any prescribed depth without a common frame if commutation is dropped. For \(p\nmid h\), the same construction with an integral trace-zero element whose residue is nonzero gives equality \(j=k\).

An experimentally available commutator agreement through any depth \(m\) now certifies overlap agreement through \(m-e v_p(h)\), provided the shallow threshold and exact-order hypotheses hold. It does not turn mere finite consistency into an exact common action. If larger cyclic coefficient groups overlap, apply the estimate to the two restrictions over the actual overlap generator, using **its order**, not the degrees of the ambient charts. This prices the missing compatibility information; the named Witt-array completion in the cited Lean path still only completes specified independent rows.
