# A dual height test for arithmetic witnesses at every Witt level

Suppose the actual characteristic-\(p\) scalar affine is connected, with pro-\(p\) fundamental group \(P\). Write
\[
 A=G_{\mathbf Q}^{\mathrm{ab},p}
   =\mathbf Z_p\ \times\prod_{q\ne p}C_{p^{v_p(q-1)}}
\]
for \(p\) odd, \(\rho:P\to A\) for its scalar marking comparison, and \(H=\rho(P)\) for the closed image. This gives a dual version of [Weil's tail-span description](https://github.com/eliottcassidy2000/math/commit/a561b622a969af3860c75b192cfdea1381258d11), at the level of **compatible scalar towers**. No finiteness of the mod-\(p\) comparison kernel is needed.

For a continuous scalar tower \(\tau:P\to\mathbf Z_p\), the following are equivalent:

1. For every \(n\ge1\), \(\tau\bmod p^n\) is the pullback of some **continuous** arithmetic character \(A\to\mathbf Z/p^n\). They need not be compatible as arithmetic characters.
2. For every \(n\ge1\), \(\tau(\rho^{-1}(p^n A))\subseteq p^n\mathbf Z_p\).
3. There is a single **algebraic** additive map \(F:A\to\mathbf Z_p\) with \(\tau=F\circ\rho\). Such \(F\) is always \(\mathbf Z_p\)-linear and continuous for the algebraic \(p\)-adic filtration, but need not be continuous in the profinite topology of \(A\).

The stronger demand of an actual arithmetic tower is exactly replacing "algebraic" by "profinite-continuous" in (3). By [the stable arithmetic comparison](fermat_actual_habiro_stable_witt_module_20261210.md) these continuous maps give only the cyclotomic line. The theorem identifies the possible enlargement by **compatibly taking limits of finite witnesses** as forgetting profinite continuity, not as adding new continuous arithmetic characters.

## Proof

A character \(A\to\mathbf Z/p^n\) kills \(p^n A\), proving (1) implies (2). Under (2), \(\tau_n=\tau\bmod p^n\) factors through the image of \(P\) in \(A/p^n A\); the factor is continuous by compactness of \(P\). The image is closed. Any continuous character on a closed subgroup \(J\) of the compact abelian group \(B=A/p^n A\), with values in \(\mathbf Z/p^n\), extends continuously to \(B\): choose an open subgroup \(U\le B\) so that \(U\cap J\) lies in the kernel, then work in the finite group \(B/U\). A subgroup character extends to \(\mathbf Q/\mathbf Z\) by divisibility, and the exponent of \(B/U\) divides \(p^n\), so its image still lies in the \(p^n\)-torsion. This proves (1). The same argument gives the finite-precision criterion for a single observed character.

For (1) implies (3), put one variable \(F(a)\in\mathbf Z_p\) on each \(a\in A\), giving a compact product. Impose the additivity and restriction equations modulo each \(p^n\). Each is a closed condition. For any finite family of conditions, take a continuous witness at the largest requested precision and choose arbitrary pointwise lifts of its values to \(\mathbf Z_p\). This solves that finite family. Compactness gives an assignment solving every congruence; separatedness makes the equalities exact. Any additive \(F\) automatically sends \(p^n A\) to \(p^n\mathbf Z_p\). Approximating a \(p\)-adic scalar by integers modulo \(p^n\) shows \(F\) is \(\mathbf Z_p\)-linear. Thus (3) implies (2).

## A sufficient condition and an explicit discontinuous example

If \(H\) is \(p\)-pure in \(A\), meaning \(H\cap p^n A=p^nH\) for all \(n\), then **every** continuous tower on \(H\) is arithmetic at every finite level separately. Condition (2) is automatic for its pullback to \(P\). Purity does not make it the pullback of a continuous arithmetic tower.

For a transparent model, let \(A_{\rm tame}=\prod_{j\ge1}\mathbf Z/p^{d_j}\) with \(d_j\to\infty\), and take the diagonal subgroup \(\mathbf Z_p\) given by reduction in each coordinate. The diagonal is \(p\)-pure: divisibility of its coordinates at all sufficiently large \(j\) forces divisibility of the underlying \(p\)-adic integer. Fix a nonprincipal ultrafilter on the indices. For \(a=(a_j)\), lift each coordinate to \(x_j\in\mathbf Z_p\) and set \(F(a)=\lim_{\mathcal U}x_j\). Compactness of \(\mathbf Z_p\) gives the limit. Changes of lifts and failures of representative-wise additivity are multiples of \(p^{d_j}\); their ultralimits vanish. Thus \(F\) is a well-defined additive extension of the identity on the diagonal. It kills every finitely supported element, which is a dense subgroup in the profinite topology, so \(F\) is not continuous there. This exhibits the dual mechanism of a synthetic enlargement; it does **not** show a pure subgroup or a discontinuous extra tower in the actual Habiro image.
