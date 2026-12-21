# The quotient coboundary in the repeated-rank lift test vanishes

In the [two-row lift test](./hadamard-automorphism-tower-repeated-rank-two-row-lift-test.md), once the common-kernel displacement relations pass, the last cocycle is automatically a coboundary for the actual repeated-rank state. Thus, after the intertwining tests, preservation of the full local displacement relation space is necessary and sufficient. There is no residual quotient obstruction here.

Write G=M₁ and L=kerρ_Z∩kerρ_E. On Z=W⊕T the image is P=Hom(T,W)⋊GL(T), with pointwise fixed W=<u,z>. On E=E₀⊕N, the V and X-seam coordinates E₀ are pointwise fixed; the old natural mark N transforms through the isolated GL(U₀) in the marked middle normal form. The two actions are independently attained: the center-action section acts trivially on E, and the old inner linear normalization acts on N naturally and trivially on Z. Therefore G/L=P×GL(N). The old linear rank is at least four, and dim T=5 with four affine factors.

For a tested candidate passing the intertwining conditions with invertible A on Z, transport its coefficient action by A⁻¹ on the output. This identifies the coefficient module with S=Hom(E,Z) under the ordinary action of P×GL(N), so it suffices to show H¹(P×GL(N),S)=0. Use
```
S=(Z⊗E₀*) ⊕ (Z⊗N*).
```
For the second summand normalize the restriction to GL(N) to zero by subtracting a coboundary: the natural-dual H¹ vanishing is Lemma 3 of the [divergence manuscript](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf), applied copywise. As P commutes with GL(N), the crossed identity then forces the values on P to be GL(N)-fixed. There are no such vectors, so the cocycle vanishes. For the first summand the restriction to GL(N) vanishes by perfectness and triviality of its action; only H¹(P,Z) remains.

For H¹(P,Z), normalize on GL(T) by the same lemma for T and by perfectness for W. On the normal elementary subgroup B=Hom(T,W), the projection of a normalized cocycle to Z/W=T is an ordinary homomorphism because B acts trivially on T. It is GL(T)-equivariant. But B is a sum of dual-natural modules and the natural module is nonisomorphic to its dual in this dimension; hence this projection is zero. The remaining restriction to B now lands in W, on which B acts trivially, so it too is a homomorphism. GL(T)-equivariance makes it zero since the dual-natural module has no trivial quotient. The normalized cocycle is zero on both generating groups, proving the vanishing.

Consequently the remaining linear equation always has a solution once the L-test holds, with exactly the previously computed 2^(2m+2) coordinate lifts for each such η. This eliminates the final quotient cohomology test, not the problem of classifying middle automorphisms preserving the displacement relations.
