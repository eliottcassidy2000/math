# Almost every large Heisenberg selector has trivial group-automorphism stabilizer

[Hadamard's Heisenberg entropy law](https://github.com/eliottcassidy2000/math/commit/47b88ae5506d1b1633254393abf5aa894cb87a65) counts marked selectors. For the Heisenberg group \(G_m\) on \(7^{2m+1}\) sites, asymptotically almost every such selector has **trivial stabilizer under \(\operatorname{Aut}(G_m)\)**. Consequently, if \(C_m\) is the labeled selector count, the number of group-automorphism orbits is
\[
 (1+o(1))\,\frac{C_m}{|\operatorname{Aut}(G_m)|}.
\]
This does not equate automorphism orbits of connection sets with arbitrary tournament isomorphism classes.

Put \(d=7^m\). The two large factors are \(\operatorname{Mat}_d(\mathbb F_8)\), paired by inversion. A uniform selector is determined there by a uniform idempotent \(E\) in one factor. Its rank \(r\) lies in \([0.4d,0.6d]\) except with probability \(8^{-\Omega(d^2)}\), by the Gaussian-binomial rank weights \({d\brack r}_8 8^{r(d-r)}\). Conditional on \(r\), its image is a uniform \(r\)-subspace.

An automorphism of \(G_m\) either swaps the two matrix factors or preserves both. Swapping cannot fix a selector: the opposite factor has rank \(d-r\), unequal to \(r\) since \(d\) is odd. On a preserved factor the action is conjugation by an invertible semilinear map \(S\) of \(\mathbb F_8^d\). If its field action is trivial, \(S\) is linear and is not scalar for a nonidentity group automorphism: scalar conjugation would fix the matrix of every group element in the faithful Schrödinger representation. If its field action is nontrivial, its cube is linear. A nonscalar cube reduces to the linear case. A scalar cube \(S^3=\lambda I\) has \(\lambda\) fixed by the nontrivial field action, since \(S\) commutes with \(S^3\), so \(\lambda=1\). Galois descent for the resulting semilinear action of \(\operatorname{Gal}(\mathbb F_8/\mathbb F_2)\) identifies the \(S\)-invariant \(\mathbb F_8\)-subspaces with \(\mathbb F_2\)-subspaces of the fixed frame. The probability of invariance is then \({d\brack r}_2/{d\brack r}_8=8^{-\Omega(d^2)}\) at balanced rank.

## Uniform linear invariance bound

For fixed field size \(q\), a uniform \(r\)-subspace in dimension \(d\) with \(0.4d\le r\le0.6d\) is invariant under any nonscalar linear \(S\) with probability at most \(q^{-\Omega(d)}\), uniformly in \(S\). Three elementary cases suffice.

* If there are two or more primary components, split them into two summands of dimensions \(t,d-t\), \(1\le t\le d/2\). An invariant subspace splits under the primary projections. With dimensions \(b,r-b\) on the two sides, compare \({t\brack b}_q{d-t\brack r-b}_q\) to \({d\brack r}_q\).
* If there is one primary component and no nilpotent part, a nonscalar operator makes the space into a vector space over a larger field \(\mathbb F_{q^e}\), \(e\ge2\). The invariant subspace count is \({d/e\brack r/e}_{q^e}\) if divisibility holds, or zero.
* Otherwise a nonzero power of the primary nilpotent part gives a square-zero endomorphism \(N\) of rank \(t\le d/2\). An invariant subspace is stable under \(N\). If \(b=\dim N(U)\) and \(a=r-b\), count choices of \(J=N(U)\subset \operatorname{im}N\), then of \(U\cap\ker N\) containing \(J\), then graph lifts from \(V/\ker N\). The exact number is
\[
 {t\brack b}_q\,{d-t-b\brack a-b}_q\,q^{b(d-t-a)}.
\]
This has the same exponent as the two-summand count in the first case, namely \(b(t-b)+a(d-t-a)\).

In the first and third cases the deficit from \(r(d-r)\) is \(b(d-t-a)+a(t-b)\). If \(b\ge t/2\) then \(d-t-a=d-r-(t-b)\ge0.15d\); if \(b\le t/2\) then \(a=r-b\ge0.15d\). Thus the deficit is at least \(0.075dt\). Gaussian-binomial constants are bounded uniformly in dimensions for fixed \(q\), and summing over at most \(d+1\) choices of \(b\) still gives exponential suppression in \(d\). The larger-field case instead loses a fixed fraction of \(r(d-r)\). This proves the uniform bound.

The number of automorphisms is \(\exp(O(m^2))\), already by counting images of a generating set of \(2m+1\) elements. A stable idempotent must have a stable image, so the union bound, together with \(d=7^m\), gives exceptional fraction \(\exp(-\Omega(d))\). Its contribution to the number of orbits relative to \(C_m/|\operatorname{Aut}(G_m)|\) is at most the exceptional fraction times \(|\operatorname{Aut}(G_m)|\), hence tends to zero. This proves the asserted asymptotic.
