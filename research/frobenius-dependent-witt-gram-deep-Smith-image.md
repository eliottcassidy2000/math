# Persistent Witt jet-Gram image in a deep fixed-frame ball

[Euler’s one-bit obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/59c755275ab14c0f411731ab3bbeead84b65012a/sources/frobenius-witt-dependent-jet-gram-one-bit-obstruction.md) gives the exact first missing alternating tuple. The subsequent digits need not be treated as unrelated obstructions. Whenever the integral derivative has full row rank over the fraction field, all sufficiently deep marked balls have an **exact affine Smith image**, and uniform marked lifts push forward uniformly to it. This handles some dependent mod-2 Krylov lists, without making a global height claim.

Keep the integral symplectic frame B and its self-adjoint operator A fixed over R=W(k), q=|k|. Let Φ(V) list the independent upper-triangular entries of the named alternating jet Grams Vᵀ B A^j V. Write d for the number of mark variables, r for the number of listed entries, and D=dΦ_V:R^d→R^r for the exact linear derivative at one chosen lift V. Assume r>0 and D has full fraction-field row rank. Let 2^κ_i be its Smith invariant factors and κ=max κ_i. For any n>κ,
```
Φ(V+2^n R^d) = Φ(V) + 2^n im D.
```
The normalized Haar measure on V+2^n R^d pushes forward to the normalized Haar measure on this affine image. Thus after dividing target differences by 2^n, the attainable fraction of arbitrary k-digit target arrays is q^(−Σ_i min(k,κ_i)); exactly q^(k d−Σ_i max(0,k−κ_i)) lifts lie above each attained target at that precision. In the limit the Smith index is q^(Σ_i κ_i). This describes the entire ball, not only a sufficient neighborhood around a solution.

**Proof.** In scaled variables x there is an exact quadratic expansion
```
[Φ(V+2^n x)−Φ(V)]/2^n = D x + 2^n Q(x)
```
with Q integral and 1-Lipschitz on R^d. In Smith form, choose a fraction-field right inverse L of D whose coefficients lie in 2^(−κ)R, setting unused coordinates to zero. Then the right side is D times the map x↦x+2^n LQ(x). The latter is an isometry of R^d: its correction is a strict contraction because n>κ. It is also surjective because solving for its inverse is a contraction iteration on the complete ball. Thus it induces a permutation on every finite residue level and preserves Haar measure. Applying D gives exactly the Smith subgroup and its uniform distribution. The finite counts then follow coefficient by coefficient in Smith coordinates. This proof uses the full derivative, which is the alternating weighted Krylov relation matrix before reduction, not just the rank of the unmarked pencil.

**Two-mark example with a nontrivial Smith factor.** Let (e₁,e₂,f₁,f₂) be a standard symplectic basis, A=diag(0,2,0,2), and take the two named marks e₁+e₂ and f₁+f₂. For depths 0 and 1 the two scalar Gram entries are (2,2). The derivative has Smith factors 1,2: variation in the two hyperbolic coordinates separately gives columns (1,0) and (1,2), and every derivative in the second row is even. Thus the mod-2 Krylov read is dependent, while the integral derivative has full row rank. In the same marked ball modulo 4, the two lifted scalars vary independently in their respective classes modulo 4 and modulo 8. Exactly half of arbitrary target arrays at sufficiently deep normalized precision are realizable. Higher precision has not erased the factor of two; it has made its cost explicit.

A truly fraction-field-dependent derivative lies outside this full-row-rank theorem. Its nonlinear image may have a thinner shape; do not infer a cross-prime or global gluing statement from the local Smith straightening.
