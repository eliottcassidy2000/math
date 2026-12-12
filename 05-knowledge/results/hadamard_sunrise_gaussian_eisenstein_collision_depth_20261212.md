# Why the T−1 and T−9 sieves are two norm tests on one triangle

The [Gaussian prime-flow chart](hadamard_sunrise_gaussian_prime_flow_triangle_20261212.md) and the [local class −1 sieve](https://github.com/eliottcassidy2000/math/blob/04e0d3a8f305732998fbb619a8d34f0ff5ec72f6/05-knowledge/results/gauss_sunrise_prime_bad_reduction_density_zero_20261212.md) can be joined without changing the marked rational lift or introducing a descent variable. Assume the six coprime slots with S=X; this is available up to reciprocal orientation for prime T. Put a_i=x_i/y_i, A=Σa_i. Then
```
 ∏a_i = A,   Σ_(i<j) a_i a_j = T,   z_1z_2z_3=iY(T−1).
```

**First norm (at T−1):** Every inert rational prime q≡3 mod 4 is absent from Y(T−1), by primitivity of each Gaussian factor z_i. At 2 the six slots are pairwise coprime, so at most one coordinate is even. All six cannot be odd: that would give exactly three factors of 1+i, whereas a rational integer times i has even Gaussian ramified valuation. Consequently exactly two vertices are odd–odd. For odd T this forces Y odd and v₂(T−1)=1. Since the odd part of T−1 then consists of split primes, it is 1 mod 4, so T≡3 mod 8. For prime T>3 the first norm also excludes T≡1 mod 3, hence T≡11 mod 24.

**Second norm (at T−9):** Let q≡3 mod 4 be an odd divisor of T−9. It cannot be 3 since 3 does not divide T−1 or prime T>3. None of the y_i is divisible by q. The a_i reduce to three roots of
```
 F(X)=X³−A X²+9X−A;       disc F = −4(A²−27)²        (mod q).
```
The discriminant of a polynomial with three roots in the residue field is a square. Since −1 is nonsquare, A²=27. For q>3, putting r=A/3 yields r²=3 and F(X)=(X−r)³. In particular all three marked coordinates reduce to the *same* r. For q≡7 mod 12, 3 is nonsquare, so this is impossible.

For the remaining q≡11 mod 12, lift r to the root of r²=3 in Z_q with the same reduction and write a_i=r+e_i. Let E=Σe_i, B=Σ_(i<j)e_i e_j, J=∏e_i. The two exact relations are
```
 2E+rB+J=0,            T−9=−2B−rJ.
```
Put m=min_i v_q(e_i)≥1. At least one e_i is nonzero since T>9. Since E is divisible by q^(2m), the scaled marks e_i/q^m reduce to a nonzero sum-zero triple (b_1,b_2,b_3). On this tangent plane the leading form in (T−9)/q^(2m) is
```
 −2Σ_(i<j) b_i b_j = Σ b_i² = 2(b_1²+b_1 b_2+b_2²).
```
This Eisenstein norm is anisotropic because q≡2 mod 3. Consequently there is no extra cancellation: **v_q(T−9)=2m exactly.** This gives the full valuation obstruction directly from the comparand data. The first norm at T−1 is Gaussian; the second at T−9 first uses Gaussian inertness to force a triple collision, then uses the Eisenstein tangent form to read its exact radial depth. These are necessary conditions; this note does not supply a global rational point at a locally admissible prime.
