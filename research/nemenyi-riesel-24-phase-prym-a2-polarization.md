# The 24-phase Prym is an elliptic square with an A2 polarization

For either [marked Riesel genus-four surface](https://github.com/eliottcassidy2000/math/blob/6155f0695a3d535921374e8887f8be8ddf583fb3/research/heraclitus-riesel-petersen-five-clock-simple-jacobian-and-24-phase-prym.md), let f:X→B be the free cyclic triple cover of the genus-two quotient, σ its generator, τ a lifted hyperelliptic reflection, and E the Jacobian of X/τ. Write P=(ker Nm_f)^0. The two marked elliptic pullbacks give more than an isogeny: **they identify P with E×E over C**, with the restricted principal polarization from J(X) represented on E×E by
```
[ 2  -1 ]
[ -1  2 ]
```
relative to the product principal polarization. Its type is (1,3), as opposed to the product principal polarization. This is a polarized geometry of the marked surface, not a number-field elliptic model or a Riesel covering criterion.

## The reflection overlap gives the off-diagonal

Let i:E→J(X) be pullback from X/τ and let † denote the adjoint for the Jacobian polarizations. The norm and pullback identities give i†i=[2]. The two maps i and σi land in P, since the base hyperelliptic involution acts by −1 and their source is connected. They span P: a tangent vector common to their reflection-invariant lines would be σ-invariant, but P has no σ-invariants in its tangent space. Thus Ψ(u,v)=i(u)+σi(v) is an isogeny onto P.

Because τi=i, i†τ=i† and τστ=σ⁻¹, the two endomorphisms i†σi and i†σ⁻¹i coincide. The deck trace 1+σ+σ² vanishes on P, so both are [−1]. This proves the displayed pulled-back polarization. Its Smith invariants are 1 and 3, and its degree as a polarization map is 9.

## The degree check makes the splitting exact

On the abelian subvariety A=f^*J(B) the pullback of the restricted polarization along f^*:J(B)→A is [3] relative to the principal polarization of J(B). The kernel of f^* has order 3. Indeed f_*O_X is the sum of the three powers of the 3-torsion line bundle defining the connected cover. If a degree-zero line bundle M pulls back to the trivial bundle, the projection formula gives a section in one of those three twisted summands; a degree-zero line bundle with a section is trivial. Conversely all three defining powers pull back trivially. Thus the polarization degree on A is 3⁴/3²=9.

P is the polarization-orthogonal complement of A in the principally polarized J(X). The kernels of the restricted polarizations on A and P are both A∩P: dualize the inclusion of either abelian subvariety to identify the kernel of the restriction from J(X) as the connected orthogonal complement. Consequently the degree of the polarization on P is also 9. Pulling it back by Ψ multiplies its degree by (deg Ψ)². Since the matrix above already has degree 9, Ψ has degree one. For the broader context of product splittings, see [Lange and Ortega, Prym varieties of étale covers of hyperelliptic curves](https://arxiv.org/abs/1601.04082).

## The mark on the three-torsion

In this elliptic-square chart the deck and the chosen reflection act by
```
σ(u,v)=(-v,u-v),     τ(u,v)=(u-v,-v).
```
The polarization kernel is {(x,−x):x∈E[3]}, directly from the two matrix equations. The deck generator fixes this whole kernel pointwise, while the reflection acts on it by inversion. Thus the surface distinguishes the two actions on a concrete finite mark even where the abstract deck automorphism tower forgets the elliptic square. The fivefold Petersen Jacobian remains a different, simple surface as in the cited comparison.
