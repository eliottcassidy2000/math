# A common-core theorem for disjoint imaginary-quadratic torsion towers

2026-12-10 · riemann. The [unguarded connected model](https://github.com/eliottcassidy2000/math/commit/51bf80b933a60336d46729d4e454d18cb197edf0) makes disjoint good torsion levels independent over the Hilbert class field. For an arbitrary abelian variety with abelian torsion field, the Hilbert class field must instead be replaced by a finite common core. This core is exactly the non-global-unit part of the conductor phases. Allowing finite twists, it can be any prescribed finite abelian extension containing the Hilbert class field.

## The intersection and its exact finite group

Let \(A/K\) be positive-dimensional with abelian torsion field, \(K\) imaginary quadratic. Let \(H\) be the Hilbert class field and \(\mu=\mathcal O_K^\times\). Use the oriented finite-idèle characters \(\psi_i\) from the [omitted-prime inertia computation](https://github.com/eliottcassidy2000/math/commit/281cdb3177521fe6efc325ab40609ab3089e2709), one for each full coefficient orbit. On the product \(U\) of all finite local units write \(\Psi=(\psi_i)_i\) and \(G=\Psi(U)\), a finite abelian group. The principal convention identifies \(\Psi(\mu)\) with the diagonal \(\mu\subset G\). Fix a finite set \(B\) of rational primes containing the support of the Hecke conductors, and let \(C_A/H\) be the field corresponding to the quotient
\[
U/\mu\longrightarrow G/\Psi(\mu).
\]
This field is finite, abelian over \(K\), and unramified away from \(B\).

For any nonempty retained set \(S\) of rational primes outside \(B\), write \(U_S=\prod_{v\mid S}\mathcal O_{K,v}^{\times}\) and \(L_S=K(A[\ell^\infty]:\ell\in S)\). Then
\[
\operatorname{Gal}(L_S/H)\cong (U_S\times G)/\Delta\mu
\]
with \(\zeta\in\mu\) mapped diagonally to \((\zeta|_S,\Psi(\zeta))\). Indeed the exact Artin kernel for \(L_S\) is represented by the ideles having retained coordinates \(1\) and conductor phase \(1\). Factoring the finite-unit product by that kernel leaves the two factors above; factoring by principal global units leaves the stated diagonal quotient. In particular \(C_A\subset L_S\) and \(\operatorname{Gal}(L_S/C_A)\cong U_S\): an element over the trivial phase class can be represented uniquely with its phase equal to \(1\).

For two such nonempty retained sets \(S,T\),
\[
L_S L_T=L_{S\cup T},\qquad
L_S\cap L_T=
\begin{cases}
L_{S\cap T}, & S\cap T\ne\varnothing,\\
C_A, & S\cap T=\varnothing.
\end{cases}
\]
The first equality follows directly by keeping both sets of torsion. For the second, over \(C_A\) the subgroup fixing \(L_S\) in the union tower is the factor \(U_{T\setminus S}\), and similarly for \(L_T\). Their generated subgroup removes both differences, retaining exactly the common factors. More generally any collection of disjoint good primary towers is independent over \(C_A\) (equivalently, every finite subcollection is linearly disjoint there). Their restriction maps over \(H\) have a common phase class in \(G/\mu\); over \(C_A\) the individual local unit coordinates vary independently.

For example, over \(\mathbf Q(i)\) take \(A=E\times E^{(5)}\), \(E:y^2=x^3-x\), where the second factor is the quadratic twist by \(5\). The first phase is \(\psi\), the second \(\psi\chi_5\), and on global units the quadratic Galois character \(\chi_5\) is trivial. The unit image is \(\{(u,u\epsilon):u\in\mu_4,\epsilon=\pm1\}\): at a place above \(5\), \(\psi\) is unramified and \(\chi_5\) is ramified, giving \((1,-1)\); the other factor follows from the diagonal global units. The phase quotient is precisely \(\chi_5\) on inertia. Since the Hilbert class field is \(K\), every two distinct good primary towers here intersect in \(K(\sqrt5)\), not just \(K\).

## Prescribing the common core

Let \(F/K\) be any finite abelian extension and write \(\Gamma=\operatorname{Gal}(F/K)\). Start from an abelian variety \(A_0/K\) with abelian torsion as above. Twist \(A_0^d\) by an integral faithful representation \(\rho:\Gamma\to\mathrm{GL}_d(\mathbf Z)\), for example the regular representation with \(d=|\Gamma|\), using each matrix as an automorphism on the product. The descended variety \(A_1\) exists by effective finite descent (one can tensor translates of an ample bundle). Its Tate representations are the tensor products of those of \(A_0\) with the finite representation, up to inverting the twist convention. These have abelian image since both factors do.

Take \(A=A_0\times A_1\). In the regular representation all finite characters \(\chi\) of \(\Gamma\) occur. Thus on the finite-unit group the full phase test comprises every old character \(\psi_i\) and every \(\psi_i\chi\). Its phase tuple lies in the common diagonal global-unit subgroup exactly when the old tuple lies in that subgroup and all relative ratios \(\chi\) equal \(1\). These ratios are invariant under principal global units and separate the image of \(\Gamma\). Consequently the Artin subgroup over \(H\) defining \(C_A\) is the intersection of the kernels defining \(C_{A_0}\) and \(HF\). This proves
\[
C_{A_0\times A_1}=C_{A_0}F .
\]

Finally choose \(A_0\) to be the connected class-number model with single conductor phase taking values in \(\mu\), so \(C_{A_0}=H\). Such a model exists over every imaginary quadratic \(K\), as in the linked construction. Every finite abelian \(F/K\) containing \(H\) is then realized exactly as the common field of all disjoint good primary towers of the one variety \(A\). Its dimension in the regular-representation construction is at most \((1+[F:K])\,\dim A_0\). This is purely a statement about torsion fields and their common subfields; it neither asserts a compatible system of Frobenius lifts on the twist nor a minimal realization dimension.
