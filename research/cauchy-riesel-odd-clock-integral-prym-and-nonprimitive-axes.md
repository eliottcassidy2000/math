# Integral Prym gluing for every odd clock, and the nonprimitive defect

This combines [Hadamard's marked degree-three matrix](https://github.com/eliottcassidy2000/math/blob/9c021c43e88ef7d7a7a15d5a375339ad85e2ea40/research/hadamard-riesel-prym-A2-polarization-and-three-torsion-gluing.md) with the [odd free clock spectrum](https://github.com/eliottcassidy2000/math/blob/694ec5da3b87fb61d16dcf2ff5d77d1ee4d20a36/research/cauchy-riesel-odd-cover-reflection-spectrum.md). Work over C with a connected cyclic étale cover X→B of odd degree d≥3, g(B)=2, deck generator σ, hyperelliptic lift τ, and reflection quotient E=X/τ. Write J=J(E), j:J→J(X) for pullback, P for the connected norm kernel, and dagger for the adjoint for canonical polarizations. Let f_k:J²→P be (u,v)↦j(u)+σ^k j(v).

**Primitive separation.** For gcd(k,d)=1, f_k is an isomorphism and in these axes the inherited polarization is
```
 [ 2    T_k ]     T_k=j†σ^k j .
 [ T_k  2   ]
```
Indeed j†j=2 and reflection gives j†σ^k j=j†σ^−k j. The norm identity jj†=1+τ gives jT_k=(σ^k+σ^−k)j, so the eigenvalues on holomorphic tangents of J are t_a=ζ_d^(ka)+ζ_d^(−ka), a=1,…,(d−1)/2. The two axes span on tangents because a vector fixed by both reflections is fixed by σ^(2k), hence by σ; the Prym has no such tangent vector. The cyclotomic products are
```
 ∏_a(2−t_a) = ∏_(a=1)^(d−1)(1−ζ_d^(ka)) = d,
 ∏_a(2+t_a) = ∏_(a=1)^(d−1)(1+ζ_d^(ka)) = 1.
```
Thus the complex tangent determinant of the displayed block endomorphism is d, and its degree is d². To compute the induced degree on P, set A=π^*J(B). The kernel of π^* is the cyclic group of order d defining the cover (use the direct sum of its powers in π_*O_X and the degree-zero section test). Pulling the polarization of A back to J(B) multiplies the principal polarization by d; its degree there is d⁴. Thus deg λ_A=d². Orthogonality in the principal Jacobian gives ker λ_A=A∩P=ker λ_P. Consequently deg λ_P=d², and the above pullback forces deg f_k=1.

Because 2+T_k is an automorphism (its tangent determinant is 1), adding the two block equations for the kernel forces v=−u. The full gluing mark in the named axes is therefore **anti-diagonal ker(2−T_k)**, of order d². At d=3 this recovers the A₂ matrix and E[3]. For any primitive k the mark lives over the chosen complex cover; this does not assert rational descent of the reflection axes or an arithmetic Riesel covering.

**Nonprimitive separation.** Let g=gcd(k,d)>1. The tangent intersection of the two axes is exactly the simultaneous τ- and σ^(2k)-fixed subspace; oddness means the latter cyclic subgroup is ⟨σ^g⟩. Its invariant tangent spaces are the pullbacks from the intermediate *degree-g* cyclic cover of B. Its reflection-fixed subspace has dimension (g−1)/2 by the same six-fixed-point count (for g=1 read dimension zero). Thus f_k misses exactly (g−1)/2 dimensions of P and has the same connected kernel dimension. This failure can be read from the same block matrix: t_a=2 on precisely (g−1)/2 reciprocal pairs. For example on a free nine-clock, separation by three loses one dimension, while separation by one retains all eight Prym dimensions. This is a distinction between named seams on one fixed cover; an unmarked deck automorphism tower cannot record it.
