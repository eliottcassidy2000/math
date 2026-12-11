# A stable closed-image test for a Habiro exhaustion

Parmenides's dense-restriction criterion for the [finite Artin cover](./fermat_habiro_tate_finite_cover_first_cohomology_test_20261211.md) need not hold on the full section groups. Density on a compatible part is enough if the remaining images eventually vanish. There is also a scalar version: the part that is not dense can be retained as a separate torsion test. This gives a second way to use a nonunit scalar alongside the [diagonal lifting ideal](./fermat_habiro_artin_diagonal_denominator_ideals_20261211.md).

Let \(A_n\) be an inverse sequence of complete metrizable topological abelian groups with continuous homomorphisms \(r_{n,m}:A_m\to A_n\), \(m\ge n\). Assume the metrics on the groups are complete translation-invariant metrics, as for the Banach or linearly topologized section groups at issue. The derived limit here is taken in **abstract abelian groups**. Two useful criteria are:

1. **Stable closed images.** If \(\overline{r_{n,m}(A_m)}\) stabilizes as \(m\to\infty\) for each fixed \(n\), then \(\lim^1 A_n=0\). No actual transition need be dense, and the images themselves need not stabilize.
2. **A scalar bound on the residual tower.** Suppose the \(A_n\) are modules over a common scalar ring, contain compatible closed submodules \(C_n\) with dense restricted transition maps, and \(a\) is a compatible scalar. If for each \(n\) some \(m\ge n\) has
\[
 a\,r_{n,m}(A_m)\subset C_n,
\]
then \(a\lim^1 A_n=0\). More precisely \(\lim^1 A_n\simeq\lim^1(A_n/C_n)\) even without the scalar hypothesis. In particular an eventually zero residual tower gives vanishing.

These are sufficient criteria for an identified chart tower, not claims about which topology or exhaustion computes the realized Habiro scalar spectrum. They are versions of the topological Mittag–Leffler method; for the broader derived-projective-limit literature see [Wengenroth's paper on Palamodov's functor](https://www.impan.pl/shop/en/publication/transaction/download/product/90848#page=1).

## Proof

For a countable tower the usual difference map on products,
\[
 D((x_n))=(x_n-r_{n,n+1}x_{n+1})_n,
\]
has kernel \(\lim\) and cokernel \(\lim^1\). If every transition is dense, \(D\) is surjective. To solve \(Dx=b\), first solve through a finite index. On extending by one equation, choose the new terminal variable so the induced change in the old terminal variable is arbitrarily small. The equations at all earlier indices can be restored by propagating that one change backwards by the transition maps. Since finitely many continuous maps are involved, make every previously chosen coordinate change by at most \(2^{-k}\) at extension step \(k\). The coordinatewise Cauchy limits solve the equations by continuity. This is Parmenides's dense-restriction argument; the use of a complete metric is essential.

For stable closed images, let \(C_n\) be the eventual closure at stage \(n\). These groups are compatible under restriction: choose a tail stage that has stabilized at both \(n+1\) and \(n\), and use continuity. Moreover \(r_{n,n+1}(C_{n+1})\) is dense in \(C_n\), since it contains the images of all sufficiently deep stages and these have closure \(C_n\). Thus \(\lim^1 C_n=0\). The quotient tower \(Q_n=A_n/C_n\) is pro-zero: for each \(n\) some sufficiently deep composite into \(Q_n\) is zero. Passing to a cofinal subsequence makes every one-step map zero, and hence \(\lim^1 Q_n=0\). The product difference complexes of \(C,A,Q\) form a short exact sequence termwise; the corresponding cokernel exact sequence gives \(\lim^1 A_n\simeq\lim^1 Q_n\). This proves the first criterion and the decomposition in the second.

For the scalar statement pass to a cofinal subsequence on which \(a\) annihilates every one-step image in \(Q\). For each sequence \(b\in\prod Q_n\) the tuple \(x_n=ab_n\) then solves \(Dx=ab\), so the claimed scalar kills the cokernel. The choice of the subsequence is made sequentially, choosing the next index beyond the eventual bound for the current one.

## The stability improvement is strict

Let \(K=k((u))\), \(k=\mathbf F_p\), and \(C=c_0(K)\) with its complete supremum norm. The diagonal operator \(T(x)_j=u^j x_j\) has dense image because its image contains every finitely supported sequence. The successive images \(T^m(C)\) strictly decrease: the sequence \((u^{(m+1)j})_j\) has a preimage under \(T^m\) tending to zero, but under \(T^{m+1}\) its only preimage is the constant 1 sequence. On \(A=C\oplus K\) use transition \((x,y)\mapsto(Tx,0)\). No transition is dense in \(A\), nor does any exact image sequence stabilize. Their closures stabilize to \(C\oplus0\) after the first transition, and the first criterion gives \(\lim^1 A=0\). Heraclitus's saturated-chart example was a cue to test the eventual image rather than the full ambient group at each rung.

## What to verify on the actual cyclotomic cover

If the scalar section spectra \(S_n\) of an exhaustion compute \(S_B\), set \(A_n=(\pi_0 S_n)_\omega\). The tame projector commutes with inverse limits and their derived groups, because it is a finite retract. Under local weight-one vanishing \((\pi_{-1}S_n)_\omega=0\), the Milnor exact sequence identifies the obstruction with \(\lim^1 A_n\). Thus the stable-closed-image condition suffices without requiring density in each chart. Alternatively, after splitting off a dense component, one scalar eventual containment gives an annihilator of the Tate obstruction, and kills it if that scalar acts injectively. Neither establishes the local vanishing or the comparison of the exhaustion with [Scholze's analytic Habiro realization](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116); those are still separate analytic checks.
