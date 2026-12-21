# The Riesel triple-cover Prym is an elliptic square with an A2 polarization

In [the marked 24-phase comparison](https://github.com/eliottcassidy2000/math/blob/6155f0695a3d535921374e8887f8be8ddf583fb3/research/heraclitus-riesel-petersen-five-clock-simple-jacobian-and-24-phase-prym.md), let π:X→B be the connected étale cyclic triple cover of a genus-2 quotient, σ a deck generator, τ a reflection lifting the hyperelliptic involution, and E=X/τ its elliptic quotient. Write P=(ker Nm_π)^0 and A=π^*J(B) inside J(X). The earlier argument gives a rational square P∼E². In fact the **two named reflection factors give an isomorphism**, and the induced polarization in that exact frame is
```
           [ 2 −1 ]
  λ_P  =  [−1  2 ] .
```
In particular it is not a product polarization. The residual overlap with A is exactly the **anti-diagonal E[3]** in this square. All statements here are over C.

### Compute both diagonals and the marked cross term

Use j:E→J(X) for pullback from the double quotient (identify E with its Jacobian), and use σj for the conjugate reflection. Both land in P. We write daggers for adjoints using the canonical polarizations of E and J(X). The norm/pullback identity for the double cover gives j†j=2. Also j is τ-fixed, τ is an isometry, and τστ=σ⁻¹. Consequently
```
j†σj = j†σ⁻¹j.
```
The norm projector 1+σ+σ⁻¹ is zero on P. Pairing with j† and j therefore gives 2+2j†σj=0, i.e. j†σj=−1 in End(E). This identifies the whole pullback polarization of f:E²→P, f(u,v)=j(u)+σj(v). Distinct reflection-fixed tangent lines span P: a common line would be fixed by σ as well, but the invariant subspace intersects the Prym tangent space trivially. Thus f is an isogeny. The integer matrix of its pullback polarization has determinant 3, so the polarization homomorphism has degree 3²=9.

### The global norm determines the degree of the local gluing

Pullback π^*:J(B)→A has kernel of order 3. For instance π_*O_X splits as O_B⊕L⊕L² for the nontrivial order-three line bundle L defining the étale cover; if a degree-zero bundle M pulls back to trivial, projection formula shows one of M,M⊗L,M⊗L² has a section, hence is trivial. Conversely these three bundles pull back trivially. Pulling the induced polarization λ_A back to J(B) gives three times its principal polarization by the degree-three norm/pullback identity. Therefore 3^4=(deg π^*)² deg λ_A, and deg λ_A=9.

Inside a principally polarized abelian variety the connected orthogonal complement of A is the kernel of J(X)→A∨, the dual of the embedding composed with the principal polarization. This kernel is connected by dual exactness. In this case it equals P: norm is adjoint to π^*, with finite isogeny from A∨ to J(B) after the dual restriction. Dually A is the connected orthogonal complement of P. Thus both polarization kernels are exactly A∩P and deg λ_P=deg λ_A=9. The pullback degree identity now forces (deg f)²·9=9, so f is an isomorphism.

The A2 matrix has kernel {(u,−u):u∈E[3]}, since its two equations say v=2u and 3u=0. Thus the addition map A×P→J(X) identifies a marked anti-diagonal three-torsion group of order nine with the corresponding polarization kernel of A. Using J(B) before quotienting by L gives a composite isogeny J(B)×E²→J(X) of degree 27. In that frame the induced polarization is the orthogonal sum of 3 times the principal genus-2 polarization and the A2 form above.

This sharpens the distinction from the simple order-five genus-2 Jacobian: the 24-phase Prym separates into elliptic axes as an abelian variety, yet the axes remain coupled by an exact integral cross term and a nontrivial torsion overlap. It does not select an arithmetic model of the elliptic quotient or prove a Riesel covering.
