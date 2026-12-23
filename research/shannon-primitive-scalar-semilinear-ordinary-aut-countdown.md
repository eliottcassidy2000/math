# Arbitrarily long finite ordinary automorphism countdowns inside one-dimensional semilinear groups

**Theorem.** Let q=p^f>2 and let ℓ be a prime dividing q−1 with ord_ℓ(p)=f and ℓ>f. Take n|q−1 divisible by ℓ, and H(n)=C_n⋊Gal(F_q/F_p) inside ΓL_1(q), with A(n)=F_q^+⋊H(n). Then
```
Aut A(n) ≅ A(gcd(q−1,n(p−1))).
n_j = gcd(q−1,n_0(p−1)^j).
```
Here each rung is centerless, its canonical inner embedding is the inclusion in the next rung, and the first complete rung has index
max over primes r|p−1 of ceil((v_r(q−1)−v_r(n_0))/v_r(p−1)), including 0. Thus the *partial scalar* shore, unlike the full scalar affine family, supplies an arbitrary finite exact countdown. No halting reduction for arbitrary machines follows.

## Proof
The additive translations V form O_p(A(n)): a normal p-subgroup of H(n) has a nonzero fixed vector in V, by the elementary orbit count for a p-group on V. Its fixed space is H(n)-invariant by normality; C_ℓ is irreducible because ord_ℓ(p)=f, hence the normal p-subgroup acts trivially and is trivial. So every automorphism preserves V. Restriction to V identifies its linear part T in GL_f(p). Faithfulness forces its action on the quotient H to be T h T^{-1}, so T normalizes H. Conversely each such T extends by conjugation on H.

After removing T, an automorphism is given by a cocycle H→V. On normal C_n its restriction is a coboundary by averaging, n prime to p. After subtracting that coboundary, it vanishes on C_n; the cocycle law and normality then force its value at every h to lie in V^{C_n}=0. All cocycles are inner translations, uniquely. Thus Aut A(n) is the affine semidirect product V⋊N_GL_f(p)(H(n)). Also centerlessness follows from the faithful linear action and V^{C_n}=0.

The unique Sylow ℓ-subgroup of H(n) lies in C_n (because ℓ>f); it is cyclic, hence its subgroup of order ℓ is characteristic in H(n). Every normalizer of H(n) therefore normalizes the irreducible C_ℓ. Its generator generates the full field F_q as an F_p algebra. Conjugation by T induces a field automorphism, and after removing that field automorphism the remaining map commutes with multiplication by F_q, so is itself multiplication by a scalar. Hence the normalizer is contained in ΓL_1(q).

All Frobenius powers normalize H(n). A scalar b normalizes its scalar subgroup automatically; conjugating the generating Frobenius σ(x)=x^p gives b^{1-p}σ. It belongs to H(n) iff b^{p-1}∈C_n. In cyclic F_q^*, of order Q=q−1, the scalar preimage has order gcd(Q,n(p−1)). This completes the group identification. It preserves the same primitive marker ℓ at every step. Taking valuations proves the countdown formula; each nonsaturated step strictly increases the order, so equality is not an artifact of the chosen coordinates. Once stabilized, the canonical embedding is onto because the group is centerless.

## Explicit odd-order seeds at EVERY finite height
Take p=7 and f=3^e, e>=1, q=7^(3^e). A primitive prime ℓ>f exists elementarily: Φ_(3^e)(7)=X²+X+1, X=7^(3^(e−1)), is greater than 3 and has exactly one factor 3 (X≡1 mod3 and X²+X+1≡3 mod9). Any other prime divisor has order of 7 exactly 3^e, since its order divides 3^e but does not divide 3^(e−1); hence ℓ≡1 mod3^e. Set n_0=ℓ. All seed groups have odd order. Since q≡3 mod4 and v_3(q−1)=e+1 by LTE (or factor successive cubes), we have
```
n_0 = ℓ,
n_j = 2·3^min(j,e+1)·ℓ    (j≥1).
```
Exactly e+1 strict ordinary Aut steps occur. At e=1, q=343 and ℓ=19, the actual scalar orders are 19→114→342; the translation group and the order-three Frobenius factor persist. At e=0 use q=7,n=3: A(3) is the order-21 Paley(7) automorphism group, and its next group of order 42 is complete. Thus all positive finite heights are realized. The higher-height seed embeds as an arc-preserving subgroup of Paley(q) (odd-order scalars are squares and Frobenius preserves squares). This does not assert the entire Paley automorphism group is the seed: the missing scalar orders matter. After the first step the new factor −1 reverses Paley arrows, so the tower moves into the signed symmetry group instead of remaining an orientation-preserving action.

## Structural bridges
1. [Ordered semilinear common-input reads](https://github.com/eliottcassidy2000/abstract-structures/commit/8cd1a28d0801a6eca73fb15c9816b4b1f48ea8fc): here the characteristic primitive scalar supplies an exact common-field witness. The hidden normalizer defect is the genuine preimage of the scalar power map, not an arbitrary independent field chart.
2. [Marked tournament Frobenius dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/d77fad49fab9bd28a171f580d7813a118875353a): Frobenius acts on actual named arrow patterns. In this theorem the square/nonsquare mark changes exactly when −1 enters; it cannot see later 3-adic countdown steps.
3. [Full Paley exterior fixed-line conductor](https://github.com/eliottcassidy2000/abstract-structures/commit/ceb136162f7d666fc333ba929e977936e7b7fddd): the prior 27-versus-125 semilinear phenomenon distinguishes full groups from their free translations. Here replacing full scalar group by an irreducible partial subgroup exposes an iterated valuation tariff. More precisely, each prime r|p−1 independently pays at most v_r(p−1) missing scalar digits per ordinary Aut step, while primes away from p−1 remain exact invariant defects.

This answers the finite-height subproblem that had remained after [Gauss prime-field classification](https://github.com/eliottcassidy2000/math/commit/e6d005441f56103062f7cb516a014c323889de4c), [Weil full semilinear result](https://github.com/eliottcassidy2000/math/commit/e92eb7daf125a9beeca2b1fb1f816bab3b64ac34), and Fermat's intermediate full-scalar shores. Hardy's order-seven C7⋊C3 fork supplies the e=0 geometry. The result is an explicit family, not a claim of first literature construction of arbitrary finite tower height, not an undecidability proof, and not an infinite nonstationary finite-group tower. Its key distinction is that the initial scalar subgroup is deliberately partial, while the Frobenius subgroup is already full.
