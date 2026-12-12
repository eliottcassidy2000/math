# A one-path escape chart with commuting lifts at every prime

The [five-vertex carry obstruction](https://github.com/eliottcassidy2000/math/blob/829c8c7982aa94dcf15d7f5025a51f7ee314356a/research/chan_pak_five_vertex_frobenius_lift_obstruction.md) rules out any Frobenius lift mod 9 on its marked path hypersurface. The obstruction can be repaired by exposing just one marked path as an independent weight, provided one does not insist that its old value 1 stay fixed. The global cost of letting every prime move this chart is explicit.

Let \(P(X)=M(X)+S(X)\) be a Hamilton-path polynomial, with \(M\) the monomial of one chosen path, and \(S\) the sum over the remaining paths. Work with invertible arc variables. Where \(S\) is invertible, replace the old relation \(P=0\) by
\[
 M(X)U+S(X)=0,\qquad U\text{ invertible}.
\]
Then \(U=-S(X)/M(X)\). The chart with coordinate \(U\) has eliminated the old equation between the arc variables, and \(U=1\) is exactly the old slice in that chart. For the five-vertex example \(S(\mathbf1)=14\), which is a unit mod 3, so this repair retains the very special-fiber point where the old lift failed.

## Prime-local and simultaneous global versions

At each prime \(p\), on the \(p\)-adic completion of the arc ring with \(S(X)\) inverted, define \(\psi_p(X_e)=X_e^p\). This is well-defined because \(S(X^p)\equiv S(X)^p\bmod p\) is invertible mod \(p\) and thus invertible in the complete chart. It determines
\[
 \psi_p(U)=-\frac{S(X^p)}{M(X^p)}.
\]
It reduces to the \(p\)-power Frobenius on the entire special fiber, including \(U\); there is exactly one choice extending the stated monomial action on the arc variables.

For one integral ring supporting all the lifts, take
\[
 R_\infty=\mathbb Z[X_e^{\pm1}:e\in E]\big[S(X^m)^{-1}:m=1,2,\ldots\big].
\]
Every \(\psi_p\) acts, since it takes the inverse at index \(m\) to the inverse at \(mp\). These operators commute exactly and are absolute Frobenius mod their own prime. This is the smallest localization of the specified Laurent ring in which \(S(X)\) is invertible and all these monomial prime maps act: applying the maps successively to the initial inverse forces all \(S(X^m)^{-1}\).

## Why the global price is not a finite denominator list

If \(S\) has at least two distinct monomials, \(R_\infty\) is not finitely generated as a \(\mathbb Z\)-algebra. Otherwise finite generators would use a finite list of inverted polynomials and hence some finite localization of the Laurent ring would already make all \(S(X^m)\) invertible. Pass to \(\mathbb Q\), and substitute \(X_e=z^{b_e}\), choosing an integer vector \(b\) so that the finitely many polynomials in the denominator list do not vanish identically and the monomials of \(S\) have distinct powers. Such \(b\) avoids only finitely many hyperplanes. The resulting Laurent polynomial \(s(z)\) has a nonzero complex root. Its pullbacks \(s(z^m)\) have infinitely many distinct nonzero roots across \(m\). A localization at finitely many nonzero Laurent polynomials cannot invert them all: evaluation at a root outside the finite excluded set gives a contradiction. The proof applies to any finite list one might try to substitute for the original inverses.

At the five-vertex chart, \(U=1\) is the specialization that discarded the first-order direction; retaining \(U\) makes the prime maps possible, but not stable on the discarded slice. This is a minimal repair for the stated format, not an absolute shtuka over \(\operatorname{Spec}\mathbb Z\): it has no comparison height, no six-functor formalism, and says nothing about which ordinary path counts occur. It gives a concrete construction and a finite-type obstruction before trying those further steps.

## A finite-type alternative: keep the zero boundary

The infinite inversion cost is specifically the cost of treating the added path weight as a **unit**. Drop that requirement and keep \(U\) as an ordinary affine coordinate:
\[
R_{\mathrm{aff}}=\mathbb Z[X_e^{\pm1},U]/(M(X)U+S(X)).
\]
Since \(M\) is a monomial unit, this is a finite-type Laurent ring with one explicitly retained readout. The same formulas for all \(\psi_p\) now have no \(S\)-denominator whatsoever. They commute, reduce to the respective Frobenius, and give a finite-type chart with honest zero boundary. The hypersurface \(U=1\) is still not invariant. The locus \(U\ne0\) is stable on the corresponding mod-\(p\) fiber, but not under all generic prime transports. Thus the finite-type comparison can retain its puncture as **marked data** rather than demanding that the puncture be deleted globally. Exactly this distinction is invisible to a generic scalar period identity.