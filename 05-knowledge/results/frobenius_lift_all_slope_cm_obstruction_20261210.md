# All-slope obstruction to individual Frobenius lifts

2026-12-10. Strengthen [Gauss's Hodge–Newton contact obstruction](https://github.com/eliottcassidy2000/math/commit/114b22ec6237c3c8b1db8c3839eca74128ec1fb5): it is enough to keep the characteristic polynomial of **each Hodge filtration piece**, not just its determinant at a contact. No polygon contact, ordinarity, or residue-degree hypothesis is needed for the resulting slope obstruction.

Let \(X/K\) be smooth proper over a number field and suppose an endomorphism of a smooth proper model over \(\mathcal O_{K,\mathfrak p}\) reduces to \(q\)-power Frobenius at a good prime \(\mathfrak p\), \(q=p^f\). Fix a cohomological degree \(i\). If \(K\) has no CM subfield, all Newton slopes in that degree must be \(i/2\). More precisely, if a noncentral slope occurs, there is a CM subfield \(E\subset K\) and the prime of \(E\) under \(\mathfrak p\) is **not fixed by its CM involution**. This holds at arbitrary residue degree and ramification index. The obstruction does not say that isoclinicity is sufficient.

## The coefficients of a Hodge piece have a common involution

Take the linear operator \(T\) induced by the lift, and let \(\Omega/\mathbb Q\) be the splitting field of its rational cohomological characteristic polynomial. Comparison and [purity](https://numdam.org/articles/10.1007/BF02684780/) say that each root \(\lambda\) is a nonzero \(q\)-Weil number of weight \(i\). Hence ordinary complex conjugation \(c\) sends each root to \(q^i/\lambda\). Since the roots generate \(\Omega\), this shows that \(c\) is central in \(\operatorname{Gal}(\Omega/\mathbb Q)\). The field is either totally real (if \(c=1\)) or Galois CM: its \(c\)-fixed field is totally real, and no embedding of \(\Omega\) is real when \(c\ne1\).

Each Hodge filtration piece \(W^h=\operatorname{Fil}^h H^i_{\rm dR}(X/K)\) is \(T\)-stable because the endomorphism is defined over \(K\). Its characteristic polynomial \(P_h\) has coefficients in \(E=K\cap\Omega\), since its roots are a submultiset of the full roots. The involution \(c\) preserves every subfield of \(\Omega\) by centrality. Thus \(E\) is either totally real or CM; in the latter case the induced \(c\) is its CM involution.

Fix the \(p\)-adic embedding associated to \(\mathfrak p\). If the place of \(E\) is fixed by \(c\), the coefficient automorphism on \(E\) extends to that completion and preserves valuations; therefore \(P_h\) and \(c(P_h)\) have the same root-valuation multiset. This is automatic if \(E\) is totally real. But \(c(P_h)\) has roots \(q^i/\lambda\), counted with the same multiplicities as the roots \(\lambda\) of \(P_h\). It follows that each Hodge step separately contains equal multiplicities of Newton slopes \(\nu\) and \(i-\nu\), normalized by \(f\).

## Weak admissibility is an equality separately on every actual slope block

Let \(D_\nu\) be the genuine semilinear slope subobject of the crystalline module. Under crystalline comparison the lift acts by the linear \(f\)-th iterate \(T\). Distinct slopes of \(T\) give coprime characteristic factors over the local field, and hence polynomial projectors in \(T\) onto the slope blocks. Thus the \(T\)-stable Hodge filtration is a direct sum of its intersections with all the \(D_\nu\) after scalar extension. In particular Hodge degrees add over that direct sum.

Good reduction supplies weak admissibility of the full filtered crystalline cohomology. Use it on the actual semilinear subobjects \(D_\nu\), not on arbitrary \(T\)-stable pieces. For each slope,
\[
  t_H(D_\nu)\le t_N(D_\nu)=\nu\dim D_\nu .
\]
The total Hodge and Newton degrees agree, and both sides add over the slope decomposition. Therefore every inequality is an equality. On the other hand, the coefficient involution gave the same dimension in **every** Hodge step of \(D_\nu\) and \(D_{i-\nu}\), including the full step, so their Hodge degrees and their dimensions agree. Equality of Newton degrees now implies \(\nu=i-\nu\) whenever that block is nonzero. Thus if \(E\)'s place is fixed there can be no noncentral slope whatsoever. A noncentral slope requires \(c\ne1\) on \(E\) and a place exchanged by \(c\), as claimed.

## Two concrete consequences

* If \(K\) contains no CM subfield and \(X\) is an abelian variety, an individual good lift requires supersingular reduction (all slopes \(1/2\) in \(H^1\)), not just failure of ordinarity. All nonordinary slope patterns containing a noncentral slope are excluded too.
* At such a base, for any \(i,f\) both odd, a Hodge filtration step of odd dimension \(n\) would have determinant in the totally real \(E\). By purity that determinant squares to \(p^{fin}\), hence forces \(\sqrt p\in K\). In particular an unramified prime cannot satisfy this. For elliptic curves over such a \(K\), good lifts at unramified primes therefore require supersingular reduction **and even residue degree**. The [supersingular degree-two control](https://app.slack.com/archives/C0CR5PHT4LR/p1796920799627079) has both properties.
