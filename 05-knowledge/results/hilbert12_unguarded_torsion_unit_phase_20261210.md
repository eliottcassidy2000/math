# Exact unguarded torsion fields and the relative unit phase

2026-12-10. Complement [Euler's fixed conductor guard](https://app.slack.com/archives/C0CR5PHT4LR/p1796921817834399): in the connected imaginary-quadratic model, one can describe the torsion field even when the torsion modulus deliberately **omits** the Hecke conductor. The surviving extension over the ordinary ray field is exactly the missing unit phase.

Use the [connected CM model](hilbert12_connected_abelian_model_every_imaginary_quadratic_20261210.md) with the full \(\mathcal O_T\)-action, the single split conductor prime \(\mathfrak m\), and \(\epsilon:(\mathcal O_K/\mathfrak m)^\times\to\mu=\mathcal O_K^\times\) restricting to inversion on \(\mu\). Let \(H\) be the Hilbert class field, \(F_{\mathfrak n}=K(A[\mathfrak n])\), and \(U_{\mathfrak n}=(\mathcal O_K/\mathfrak n)^\times\). Suppose \((\mathfrak m,\mathfrak n)=1\) and that \(\mathfrak n\) separates ideal classes in the sense of [the root-of-unity valuation test](hilbert12_connected_exact_finite_ray_fields_20261210.md): it suffices that \(\mathfrak n\) contain a place over an odd rational prime unramified in \(K\), or a local valuation threshold strictly exceeding \(1/(p-1)\).

Then inside the ordinary ray field of the joined modulus,
\[
  H\subset K_{\mathfrak n}\subset F_{\mathfrak n}\subset K_{\mathfrak m\mathfrak n},
  \qquad
  [F_{\mathfrak n}:H]=|U_{\mathfrak n}|,\quad
  [F_{\mathfrak n}:K_{\mathfrak n}]=|\operatorname{im}(\mu\to U_{\mathfrak n})|.
\]
Moreover \(F_{\mathfrak n}K_{\mathfrak m}=K_{\mathfrak m\mathfrak n}\) and \(F_{\mathfrak n}\cap K_{\mathfrak m}=H\). The inertia at \(\mathfrak m\) in \(F_{\mathfrak n}\) is exactly the image of \(\mu\) in \(U_{\mathfrak n}\), even though \(\mathfrak n\) is coprime to \(\mathfrak m\).

## Derivation on the actual finite ray group

As before, trivial action means \(\chi(\mathfrak a)\equiv1\bmod\mathfrak n\mathcal O_T\), and the separation hypothesis forces \(\mathfrak a\) principal. This proves that \(H\) is contained in \(F_{\mathfrak n}\). A ray-trivial principal generator at \(\mathfrak m\mathfrak n\) acts trivially as well, giving the upper containment. On the principal part of the ray group over \(H\), the exact character is
\[
  (U_{\mathfrak m}\times U_{\mathfrak n})/\mu_{\rm diag}
       \ \longrightarrow\ U_{\mathfrak n},\qquad
       [(a,b)]\longmapsto\epsilon(a)b .
\]
The formula is well-defined because \(\epsilon(\zeta)=\zeta^{-1}\) for \(\zeta\in\mu\). It is onto from the second factor. A kernel representative has \(b=\epsilon(a)^{-1}\) in \(U_{\mathfrak n}\); multiply both coordinates by the diagonal unit \(\epsilon(a)\) to normalize it to \((a',1)\) with \(\epsilon(a')=1\). This normalized representative is unique since \(\epsilon\) is injective on \(\mu\), even if \(\mathfrak n\) does not separate all units. Thus the kernel is precisely the image of \(\ker\epsilon\) in the first factor. Its projection to \(U_{\mathfrak m}/\mu\) is an isomorphism, since \(U_{\mathfrak m}\) splits as \(\ker\epsilon\) times the unit subgroup. This proves the two compositum/intersection statements. Projecting the torsion character further to \(U_{\mathfrak n}/\operatorname{im}\mu\) recovers the ordinary ray character modulo \(\mathfrak n\), giving the exact intermediate degree. Finally, at the unramified Hilbert base, the inertia of the ray group at \(\mathfrak m\) is the image of \(U_{\mathfrak m}\times\{1\}\), and our map sends it onto \(\operatorname{im}\mu\), as asserted.

## Combining two unguarded levels

For two coprime class-separating \(\mathfrak n_1,\mathfrak n_2\) prime to \(\mathfrak m\), the two torsion fields are linearly disjoint over \(H\):
\[
 F_{\mathfrak n_1}F_{\mathfrak n_2}=F_{\mathfrak n_1\mathfrak n_2},
 \qquad [F_{\mathfrak n_1\mathfrak n_2}:H]
      =|U_{\mathfrak n_1}|\,|U_{\mathfrak n_2}|.
\]
The equality of fields follows by the coprime torsion decomposition, and the degree by the exact quotient above. Nonetheless, inertia at the shared conductor \(\mathfrak m\) in the compositum acts **diagonally** by the same unit phase, not independently on the two packets. If both moduli separate units, the two ordinary ray fields alone have compositum of index \(|\mu|\) in \(K_{\mathfrak n_1\mathfrak n_2}\), while the two torsion fields together contain that joined ray field with index \(|\mu|\) in the other direction. The extra phases are sufficient to recover the missing mixed comparison.

For the class-number-three base \(\mathbb Q(\sqrt{-23})\) with the chosen prime \(\mathfrak m\) above 3, \(\ker\epsilon=1\). The prime 5 is inert, so \(|U_{(5)}|=24\). Hence \(F_{(5)}=K_{\mathfrak m(5)}\) has degree 72 over \(K\), while \(K_{(5)}\) has degree 36. The exact factor two is the conductor's unit phase, not a failure of the model to distinguish ideal classes.
