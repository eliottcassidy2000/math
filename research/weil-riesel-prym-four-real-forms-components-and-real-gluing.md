# Connected real Pryms and three real points in the odd gluing mark

Start with [the four polarized real forms of E² with A₂ pairing](https://github.com/eliottcassidy2000/math/blob/7179c52537128b4bdf836b63f601348c7532cc2a/research/lagrange-riesel-triangular-prym-four-polarized-real-forms.md). In the two commuting forms, conjugation acts componentwise through a real elliptic form. In the two inverting forms, it swaps the two coordinates after the same elliptic conjugation. Counting connected components of the real loci gives:
```
complex j       commuting forms       inverting forms
j < 1728            1, 1                   1, 1
j = 1728            1, 4                   1, 1
j > 1728            4, 4                   1, 1
```
In particular, at the endpoint j=1728 just **one** polarized real form is compatible with *both* deck commutation and the signed clock's necessary one-real-oval condition. This condition is necessary; it is not a universal existence assertion for real forms or for marked graph embeddings. The [rational endpoint model](https://github.com/eliottcassidy2000/math/blob/24cb6f73875a0c11fb8d94b50648e3aedb5e8769/research/gauss-riesel-signed-cover-dense-elliptic-j-range.md) realizes it.

## Why the table is exact

Let c_u be the chosen antilinear elliptic involution (the unit class times reference conjugation). A commuting form fixes E_u(R)×E_u(R). An inverting form can use the swap as its representative, so its fixed locus is the real graph `(x,c_u(x))` parametrized by all of E(C), a connected real two-torus.

For the commuting forms use a smooth real Weierstrass equation y²=x³+Ax+B. It has two real components exactly when the cubic has three real roots, equivalently discriminant Δ>0. When B≠0, the sign of j−1728 is the sign of Δ, directly from j=1728·4A³/(4A³+27B²) and Δ=−16(4A³+27B²). Thus each elliptic real form has one component when j<1728, including j=0, and two when j>1728. At j=1728 take B=0 and A>0 or A<0: they have one and two real components respectively, and give the two unit classes distinguished in the classification.

## The gluing is real in all four forms, but only three of its points are real

Use the [anti-diagonal gluing](https://github.com/eliottcassidy2000/math/blob/9c021c43e88ef7d7a7a15d5a375339ad85e2ea40/research/hadamard-riesel-prym-A2-polarization-and-three-torsion-gluing.md), K={(x,−x):x∈E[3]}. On K the componentwise real structure acts as c_u, while the swapping structure acts as −c_u. On the two-dimensional F₃ space E[3], c_u is anti-symplectic: complex conjugation inverts the Weil pairing and the elliptic unit preserves it. Hence c_u has determinant −1, and its eigenvalues are +1 and −1 since c_u²=1 and the characteristic is odd. The same is true for −c_u. In every form, **K(R) is cyclic of order 3**; the other six points occur in conjugate pairs. Swapping selects the other eigenline under the anti-diagonal identification. Thus the number of real glued points alone cannot identify the real form.

Whenever the addition A×P→J(X) is a real isogeny with this order-nine kernel, it is surjective on real points: the real Galois obstruction is H¹(C₂,K)=0, since cohomology is killed by 2 and K has odd order. Its real kernel is exactly the three fixed points. It also induces an **isomorphism on component groups**. A quotient isogeny of odd degree has an inverse up to some odd multiplication map, and the component group of a real abelian variety is killed by two (double any real lift by adding a lift to its conjugate on the complex universal cover). Consequently odd gluing cannot merge any of the real components counted in the table.

The [signed real oval](https://github.com/eliottcassidy2000/abstract-structures/blob/e03f442df004c4f1dde0278a01a22ed3a639a7a0/abstract-concepts/signed-clock-real-elliptic-oval.md) is the relevant real condition; the [fixed-base Prym symmetry count](https://github.com/eliottcassidy2000/math/blob/4867b1bb68264262c87e64ca9441e29175bdf036/research/weil-riesel-prym-polarized-symmetry-and-fixed-base-gluing.md) tests an entirely different action on all nine torsion points. A useful arithmetic contrast is the [prescribed finite-prime real-sign twist](https://github.com/eliottcassidy2000/math/blob/9f8d2020635c8c4387131ac82ee98536ef4f2b1c/research/weil-riesel-free-real-clock-with-prescribed-local-frobenius.md): changing finite Frobenius charts need not change the real sign. The real topology here still says nothing about the prime covering or rational rank.
