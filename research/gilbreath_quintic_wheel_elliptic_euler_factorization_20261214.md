# The quintic wheel factors into elliptic, symmetric-square, and branch Euler factors

Start with the [exact Bring wheel identity and its elliptic quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/6dc54eac522759339dfb2f64531c35c281c324e3/abstract-concepts/gilbreath-quintic-elliptic-trace.md). Contrast the [generic cubic wheel](https://github.com/eliottcassidy2000/math/commit/7dab9b8427c04a019c6292159a83be76faabe9b2), where a direct character count gives the whole gain. For the quintic the exact formula yields a genuinely elliptic factor to the power 1/11. After removing it one still sees a specific symmetric-square factor.

For p>5 put V_p=30W_p/(11p) and a=a_p for E: Y²=X³−35X²+400X−1600. Write V_p=1+(a+B_p)/(11p) with B_p=−4−24[p≡1 mod 5]+15η_p. The cubic z³−3z²+8z−16 is irreducible by the rational-root test and has discriminant −3200. Let ε and σ be the sign and two-dimensional standard representations of its S₃ splitting group; let χ be any primitive character of order four mod 5. The root indicator has character decomposition η=(2−ε+tr σ)/3, since a permutation of the roots has a fixed point precisely for the identity and transpositions. Character orthogonality on the mod-5 units then gives
```
B_p = −5 ε(p) + 5 tr σ(Frob_p) − 6 (χ(p)+χ²(p)+χ³(p)).
```
In particular there is no trivial character in the branch correction.

**Factorization.** Use arithmetic Frobenius normalization: L_p(E,1)=(1−a/p+1/p)^−1 and L_p(Sym²E,2) with eigenvalues α²,p,β² at p^−2, where α+β=a and αβ=p. Use L_p(ρ,1)=det(1−ρ(Frob_p)/p)^−1 for finite-image ρ, and ζ_p(1)=(1−1/p)^−1. Then
```
V_p = R_p · ζ_p(1)^(5/121) · L_p(E,1)^(1/11)
          · L_p(Sym²E,2)^(−6/121)
          · L_p(ε,1)^(−5/11) · L_p(σ,1)^(5/11)
          · [∏_(j=1)^3 L_p(χ^j,1)]^(−6/11),
log R_p = O(p^−3/2).
```
All fractional powers here use positive real factors; pair the conjugate Dirichlet factors first. Thus ∏R_p converges absolutely to a positive finite constant. The finite product of the elliptic central factors is retained as it stands.

**Verification.** Hasse gives a=O(√p). Expanding the three local logarithms through the requisite order,
```
log V_p             = a/(11p) + B_p/(11p) − a²/(242p²) + O(p^−3/2),
log L_p(E,1)        = a/p − 1/p + a²/(2p²) + O(p^−3/2),
log L_p(Sym²E,2)   = (a²−p)/p² + O(p^−2).
```
The coefficient 5/121 of the scalar Euler factor balances the 1/p term. The branch characters supply B_p/(11p) to error O(p^−2). Direct wheel enumeration and point counts agreed at 1,228 primes from 7 through 10,009; the partial remainder product was 0.94362145 at 97, 0.94296610 at 997 and 0.94292795 at 9,973. These values illustrate convergence; the proof is the uniform summable error.

**A wheel-only growth consequence.** After dividing by the partial product ∏L_p(E,1)^(1/11), the product ∏V_p grows as (log Y)^(5/121+o(1)) through primes p≤Y. Indeed each branch character has Chebotarev mean zero (apply [effective Chebotarev](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf) in the fixed compositum, or just use the harmonic o(log log Y) consequence of density). The second moment of a_p/√p is 1 by [Sato–Tate](https://annals.math.princeton.edu/2010/171-2/p04) for this elliptic curve with nonintegral j. Partial summation therefore gives Σ_(p≤Y)(a_p²/p−1)/p=o(log log Y). The scalar term uses Mertens' theorem. This does not claim the elliptic central prime-cutoff product converges or that these local weights count consecutive prime blocks.

## Sharper consequence: a positive limiting constant around the central factor

[The independent local calculation](https://github.com/eliottcassidy2000/math/commit/ba0bbb466e68c38acaa35b989cfe9d2d276d0321) uses U_p^11; the logarithmic exponent 5/11 in that normalization becomes 5/121 here. One can replace the preceding o(1) in the exponent by an exact asymptotic with a positive constant:

    ∏_(5<p≤Y) V_p  ~  C (log Y)^(5/121) ∏_(5<p≤Y) L_p(E,1)^(1/11),    0<C<∞.

Indeed, [Thorner's effective symmetric-power prime sum, Proposition 2.1 with m=2](https://arxiv.org/abs/2002.10450), for the fixed non-CM weight-two newform of E, bounds Σ_(p≤x) (a_p²/p−1)log p by O_E(x exp(−c_E√log x)). Partial summation implies convergence of Σ_p(a_p²/p−1)/p, hence convergence of the prime-cutoff symmetric-square factor to a positive number. The fixed-compositum effective Chebotarev bound similarly gives convergence of Σ_p B_p/p. Then the absolutely convergent remainder and Mertens' product theorem give C. Explicitly it is the tail Mertens constant for p>5 raised to 5/121 times the limiting product of all the symmetric-square, branch and remainder factors displayed above. The central elliptic factor still remains a prime-cutoff product; no convergence of that factor is used.
