# Exact repair precision for a marked bank of Witt clocks

The [overlap digit gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/06e6ea0ce2b6e4e569b9029e5fe0baa0845c88aa/sources/heraclitus-witt-frame-marked-frobenius-overlap-digit-gate-20261215.md) detects exact descent under extra exact torsion and commutation assumptions. There is also a quantitative answer without either assumption: how much of an arbitrary clock bank can survive an exact repair, keeping the already marked integral vectors unchanged?

## Rooted certificate

Take \(R=W(\mathbf F_{p^m})\), Witt Frobenius \(\sigma\), and marked invertible semilinear operators \(T_i=A_i\sigma^{s_i}\) on \(R^n\). Let \(g\) generate the subgroup spanned by the coefficient powers, let \(h=\operatorname{ord}g\), and write \(\sigma^{s_i}=g^{a_i}\). Choose any signed word \(S\) in the \(T_i\) projecting to \(g\), for instance from Bézout on the exponents, in any one fixed order. Let \(v_1,\dots,v_r\in R^n\) have independent reductions. For a linear matrix or a vector, \(\nu\) is the minimum entry valuation, with \(\nu(0)=+\infty\).

The maximal number of initial p-adic digits that can be preserved in every clock by a repair of the form \(T_i'=B g^{a_i}B^{-1}\), while keeping those vectors as exact first columns of the integral frame \(B\), is
\[
d=\min\{\nu(S^h-I),\ \min_i\nu(T_i S^{-a_i}-I),\ \min_j\nu(Sv_j-v_j)\}.
\]
The middle terms are linear maps, as required for the definition of \(\nu\). The minimum ignores an empty list. No commutation or order of the given clocks is required; only the repaired bank has to satisfy those laws. The answer is independent of the word. If a single given clock projects to \(g\) and already has exact order \(h\), one may additionally keep that clock completely unchanged, provided the marked vectors are already fixed by it.

**Necessity.** A repaired bank reduces to the original bank at each retained precision. Its signed word for the generator is \(BgB^{-1}\), which has period \(h\) and fixes the columns. Consequently every displayed discrepancy vanishes at the retained precision.

**Sufficiency.** For a finite precision \(k\le d\), the reduction of \(S\) is a cyclic semilinear action on \((R/p^k)^n\) and each marked clock reduces to its required power. By [finite étale descent](https://stacks.math.columbia.edu/tag/0D1W), its invariants are a free rank-\(n\) module over the truncated unramified fixed ring. The independent marked columns extend to a basis there. Lift the whole basis over \(R\), retaining the original integral marked columns literally; the determinant is a unit since the reduction was a basis. Conjugate coefficient Frobenius by this lift. At \(d=\infty\) the same descent works directly over \(R\). At \(k=0\) just complete the primitive marked columns. For the exactly periodic anchored clock, work in its invariants over \(R^g\); the asserted extension follows by lifting a basis of the special fiber of that invariant module.

This is a rooted path dictionary: compare each named arc with its route along the generator, retain one closing return, and keep one discrepancy per prescribed vector. No complete pairwise comparison bank is needed. Semilinear returns must be multiplied as operators, not as untwisted coefficient matrices.

## Construct without division by the cycle length

At finite precision choose \(b\) with coefficient trace one (the residue-field trace is onto and a lift with unit trace can be rescaled). Then
\[
P(v)=\sum_{j=0}^{h-1} g^j(b)S^j(v)
\]
is a projector onto the invariant module. Select independent residue columns from it, while retaining the marked columns. If the original clock matrices have determinant one, the determinant of the mod-\(p^k\) invariant frame belongs to the truncated fixed ring; with a spare column scale there to determinant one, then lift and correct by a unit congruent to one. With a fully specified frame one needs its actual determinant to be one. Thus the finite repair leaves every retained digit and every specified integral vector intact, also when \(p\mid h\).

## Exact orders alone do not give a noncommuting digit gate

Take \(m=p^2\), \(T_1=\sigma\), and \(T_2=B\sigma^pB^{-1}\) where \(B=I+p^k[\alpha]E_{12}\) and \([\alpha]\) is the Teichmüller lift of a normal-basis generator. Both operators have the exact prescribed orders, and both coefficient determinants are one. Direct multiplication gives the second clock coefficient \(I+p^k([\alpha]-\sigma^p[\alpha])E_{12}\). Its overlap with \(T_1^p\) agrees through \(k\) digits and fails at \(k+1\). Also \((\sigma-1)(1-\sigma^p)\alpha\ne0\): it is a nonzero polynomial of degree \(p+1<p^2\) in the Frobenius shift applied to a normal-basis generator. Thus the clocks do not commute, and even the commutator fails first at \(k+1\). The optimum repair precision is exactly \(k\), achieved by keeping \(T_1\) and replacing \(T_2\) by \(T_1^p\). This holds for every \(k\ge1\), including at 2.

## Lean boundary

[Original P.M57077:16–23](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-13/src/P/M57077.lean#L16-L23) uses w607613 among the inputs to the combined estimate. [P.M33362:87–155](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-13/src/P/M33362.lean#L87-L155) provides the source's prescribed Witt-frame completion. The exact repair here is a separate finite/unramified comparison theorem. It neither asserts that the source uses independent arbitrary clocks nor controls the global arithmetic height of the repaired frame.
