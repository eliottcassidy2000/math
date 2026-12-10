# Separate prime tracks are forced in the residue-radial carry construction

2026-12-10. This is a structural converse to the [proper face-filtration carry model](fermat_proper_integral_frobenius_face_gluing_20261210.md) and the [realization of arbitrary integral strings](https://github.com/eliottcassidy2000/math/commit/d77a70c9c7ebdf92d5f54617fe622241bbbc55a1). It applies on the explicit carry charts, not to arbitrary proper test schemes or actual absolute shtukas.

Let \(m=\prod_{\ell}\ell^{a_\ell}\). Take one ideal \(I_{\mathbf v}\) per capped valuation vector \({\mathbf v}\in\prod_\ell[0,a_\ell]\) of the last-coordinate residue \(j\bmod m\); at the zero chart the residue summand consists of \(I_{\mathbf v(j)}z^j\) over the usual base with \(t=z^m\). Suppose this gives a subalgebra and each power \(x_i\mapsto x_i^\ell,\ z\mapsto z^\ell\) for the marked primes descends. Take the ideals to be monomial with integral unit coefficients, allowing nonradical ones. Write \(J_{\mathbf v}=\sqrt{I_{\mathbf v}}\) in the transverse polynomial ring. Then
\[
 J_{\mathbf v}=\bigcap_\ell J_{(\mathrm{top},\ldots,v_\ell,\ldots,\mathrm{top})}.
\]
In particular for squarefree Stanley–Reisner ideals the associated simplicial filtration is **exactly a union of independent prime strings**:
\[
 \Delta(\mathbf v)=\bigcup_\ell \Delta(\mathrm{top},\ldots,v_\ell,\ldots,\mathrm{top}).
\]
The prime 2 causes no exception.

## Proof

For transverse monomials \(f\in I_{\mathbf v}\), the marked \(\ell\)-power sends \(f\) to \(f^\ell\) at valuation vector increased by one in its \(\ell\)-coordinate (capped at the top); the other valuations stay fixed. This implies \(J_{\mathbf v}\subseteq J_{\mathbf v+\mathbf e_\ell}\), including at the cap. It follows by taking a monomial power if the original \(f\) is only in the radical.

Call a coordinate active if it is below the cap. Suppose \(\mathbf v,\mathbf w\) have disjoint active coordinate sets. By CRT, choose a residue \(j\) with exactly vector \(\mathbf v\), zero at each inactive local factor, and \(k\) likewise for \(\mathbf w\). Since at each prime at least one of those local residues is zero, \(j+k\) has vector \(\min(\mathbf v,\mathbf w)\) exactly, even over the dyadic factor. Closure under carry multiplication then gives \(I_{\mathbf v}I_{\mathbf w}\subseteq I_{\min(\mathbf v,\mathbf w)}\). If the ordinary monomial multiplication introduces a \(t\)-carry, membership still requires this coefficient inclusion because the residue module is \(I_{\min}\) extended to the polynomial ring in \(t\), and multiplication by \(t\) cannot change membership of a transverse coefficient. Taking radicals gives \(J_{\mathbf v}\cap J_{\mathbf w}\subseteq J_{\min(\mathbf v,\mathbf w)}\); the reverse inclusion follows from monotonicity. Build any vector by taking meets of vectors each active in just one coordinate. At every step their active sets are disjoint, so the equality iterates. For Stanley–Reisner ideals, intersection is exactly union of complexes.

Conversely any decreasing strings with a common top complex (in the proper construction the top complex is void) give this union, and they satisfy the carry and power rules: the valuation of a sum is coordinatewise at least the minimum, and the sum-side complex at that minimum is exactly the union of the two source complexes. Thus in the squarefree radial model the formula is a characterization, not just a necessary test.

## What it does and does not exclude

For two primes, consider a square whose lower corner is a nonempty complex and whose two outgoing single-prime successors and upper corner are void. This is a decreasing square, but cannot occur as the actual residue-marked face or cochain square in this construction: the lower corner must be the union of the two successors. This does not exclude a prescribed square of **cohomology groups alone**, since a union can have cohomology even when its pieces are acyclic. Nor does it exclude new coupled information in nonradical scheme structure, in nonradial residues, or on a different chart. It says why simply assigning arbitrary simplicial data to a product of valuation chains does not extend the integral-string realization.

Archive draws: [Moore partial-flag repair](https://github.com/eliottcassidy2000/math/commit/1ea98cba) for testing a global extension on disjoint local marks; [off-line tournament covariance](https://github.com/eliottcassidy2000/math/commit/e7bba653) for separating independent modes before asserting coupling; [trace-gauge thresholds](https://github.com/eliottcassidy2000/math/commit/401e0e63) for distinguishing a literal dyadic obstruction from one removed by using the right coordinates.
