# A curved Habiro Artin–Schreier–Witt normal form at every length

Let \(R\) be the curved model over \(\mathbf F_p((u))\) and \(E\) its bounded-coefficient subfield. Extend [Fermat's primitive-ray normal form at length one](https://github.com/eliottcassidy2000/math/commit/22ce5045dccb70b088dea246f0e8cd153e98400e4) and the [scalar wild-class gap](https://github.com/eliottcassidy2000/math/commit/0d00bdae4d3f6bb601b027499b5e8a81c4a5e55e).

Let \(\Gamma_-\) be the primitive lexicographically negative exponents \((a,b)\in\mathbf Z^2\): \(a<0\), or \(a=0,b<0\), and not both coordinates divisible by \(p\). For \(n\ge1\) let \(N_n\) be the module of \(\mathbf Z/p^n\)-valued families on \(\Gamma_-\) whose **nonzero support** is curved-admissible. Then
\[
 H^1_{\rm et}(\operatorname{Spec}R,\mathbf Z/p^n)
                 \simeq \mathbf Z/p^n\oplus N_n
\]
canonically in the coordinates \(u,t\). The representative of a family is the sum of Witt vectors \(c_0[1]+\sum_{\gamma=(a,b)}c_\gamma[u^at^b]\), taken in \(W_n(R)\). The isomorphism is compatible with truncation in \(n\). The scalar field \(E\) gives exactly the submodule where the primitive \(u\)-indices \(a\) of the nonzero coefficients have a common lower bound.

Concretely, admissibility means that only finitely many supported negative exponents have \(b\le0\); on the remaining support, \(|a|/f(b)\to0\) outside finite subsets. Thus the scalar-relative quotient is exactly the family module modulo families supported at bounded negative \(u\)-depth, not just a lower bound on its cardinality. This concerns ordinary algebraic étale torsors of the curved model, not comparison with the actual chart.

## Summing the Witt representatives

Give \(W_n(R)\) its finite product topology on Witt coordinates. In any target additive cutoff of \(R\), continuity of multiplication and the ultrametric inequality give a smaller cutoff such that every product of at most \(p^{n-1}\) elements in it stays in the target cutoff. The coordinate polynomials for a finite Witt sum have zero constant term and weighted degrees at most \(p^{n-1}\), hence ordinary degrees at most that bound. These bounds do not depend on the number of summands. Therefore the sum of an arbitrary finite number of Witt vectors from sufficiently small coordinate neighborhoods stays small in the target; this uses additivity of the cutoff, not a same-stage algebra norm. In an admissible family the monomials tend to zero off finite subsets. Its Witt summands also tend to zero because \(c_\gamma\) ranges over a fixed finite coefficient ring. The finite partial sums are consequently Cauchy, giving the stated representative. In particular the recipe is additive and respects truncation.

For the restrictions to \(E\), if the \(u\)-valuations are bounded uniformly below, the coordinates of every finite partial sum have common lower bounds depending only on this bound and \(n\), again by the fixed degree bound of the Witt polynomials. The same bounds hold after taking the limit. Thus the representative belongs to \(W_n(E)\) in this case.

## Induction on Witt length

The [Artin–Schreier–Witt sequence](https://annals.math.princeton.edu/wp-content/uploads/annals-v180-n1-p06-p.pdf#page=5) identifies the indicated cohomology with \(W_n(R)/(F-1)W_n(R)\): on the affine scheme the additive Witt sheaves have no positive-degree cohomology, by their finite filtration with additive structure-sheaf quotients. The same sequence gives \(H^2(\mathbf Z/p^j)=0\) for every finite \(j\). Connectedness gives surjectivity on constants, so the coefficient sequence yields a short exact sequence
\[
 0\longrightarrow H^1(\mathbf Z/p^{n-1})
 \xrightarrow{V}H^1(\mathbf Z/p^n)
 \longrightarrow H^1(\mathbf Z/p)\longrightarrow0.
\]
Here the left map is induced by Verschiebung. On Witt classes, \(p\) times a lift from length \(n-1\) agrees with \(V\) of the shorter class, since multiplication by \(p\) is \(VF\) on the truncated coordinates and \(F\) acts as the identity in the quotient. These identities persist for the convergent sums above.

The family modules have the same exact row, with left map multiplication by \(p\) on each coefficient: supports shrink under reduction and a chosen lift of a family can use exactly its old support. Fermat's length-one normal form identifies the right term. The representative map intertwines the rows, proving the claim by induction. Over \(E\) the same induction uses its length-one normal form: the positive Frobenius sums preserve a uniform \(u\)-lower bound, and the negative downward-ray reductions only increase the \(u\)-indices. Thus precisely the bounded-depth families occur from \(E\), at every length.

As a corollary, compatible \(p\)-power characters are exactly the \(\mathbf Z_p\)-valued coefficient families with admissible support **modulo \(p^n\) for each \(n\)**, plus the constant coordinate. This is generally more permissive than requiring the full \(\mathbf Z_p\)-support to be admissible. On the scalar side the lower bound on the primitive \(u\)-indices is also imposed separately at each \(n\).

The archive [Hasse bracket truncation](https://github.com/eliottcassidy2000/math/commit/fa32fc98bcc337583418e8837e8648afc577020d) suggested exploiting a length-dependent finite polynomial degree rather than seeking a common multiplication cutoff, and the [primitive trace-free layer](https://github.com/eliottcassidy2000/math/commit/63571c77646f6d7688e292611e1a5eedd3b51538) suggested retaining the primitive exponent labels through every truncation.
