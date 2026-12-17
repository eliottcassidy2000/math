# Möbius inversion exactly removes the Frobenius power-class loss

Let L/K be finite Galois with group G. For a conjugacy class [σ], let n_σ=ord(σ), z_σ=|C_G(σ)|, and E_σ=L^<σ>. Use only primes v of K **unramified in L/K**, and write C_σ(X) for the number of such v of norm ≤X with Frobenius in [σ]. Let A_σ^good(X) count primes of E_σ of norm ≤X over those good v, whose cyclic Frobenius in L/E_σ is σ. Put B_σ=n_σ A_σ^good/z_σ. Then, over any base K,
```
B_σ(X) = Σ_(f≥1) (1/f) Σ_[τ]: τ^f~σ, ord(τ)=f ord(σ) C_τ(X^(1/f)).
C_σ(X) = Σ_(f≥1) (μ(f)/f) Σ_[τ]: τ^f~σ, ord(τ)=f ord(σ) B_τ(X^(1/f)).
```
Both sums are finite, with f≤|G|/n_σ. The order filter is essential: this is not an inversion summing all roots without their orders. No analytic input is required for the identities.

## Proof

At a good v with Frobenius τ, the primes of E_σ are the Frobenius orbits on G/<σ>. A counted orbit of length f has cyclic Frobenius σ precisely when τ^f is conjugate to σ and ord(τ)=f n_σ. In that case its norm is (Nv)^f and there are z_σ/(nf) such orbits, by the conjugator count in the [rational-base transfer](https://github.com/eliottcassidy2000/math/blob/67a97fa7259c8134e8b1cb627fb517a264176f46/research/chebotarev-rational-base-proper-power-surcharge.md). This orbit calculation uses relative residue degree and works unchanged over K. Scaling gives the first identity.

Let T_f be the operator which sums over the named f-roots in that display and evaluates at X^(1/f), without its factor 1/f. Then T_f T_g=T_(fg). In fact, for any final class [ρ], the intermediate class is forced to be [ρ^g]; if ρ has the required order fg n_σ, its g-th power has order f n_σ. Conversely both order tests imply the final test. The powers of X also compose. Thus multiplying the first operator sum by Σ μ(g)T_g/g gives coefficients (1/m) Σ_(g|m) μ(g), which vanish except at m=1. This proves the exact inverse.

As a calibration, for a double transposition σ in S₄ the only proper root class is the 4-cycle class τ, with f=2, so C_σ(X)=B_σ(X)−B_τ(√X)/2. For a nonidentity class in S₃ there are no terms to subtract.

## Relative ramification and the source bound

The full abelian count A_σ of the source only requires a prime to be unramified in L/E_σ. If its restriction v ramifies in L/K, it is ramified in E_σ/K by the ramification index tower. There are at most log N_{K/Q}(disc(E_σ/K))/log 2 such exceptional primes, by the relative different. One can therefore replace each B in the inverse by the full abelian normalized count with an explicit error, paying these exceptions at their own class and scales. Since the Möbius coefficients have both signs, this error must be charged on the correct side; it is not automatically one-sided. This agrees with the relative discriminant in the [direct cyclic witness route](https://github.com/eliottcassidy2000/math/blob/3f9bb5fb1da064727d4fd030e539678d4d8800d5/research/chebotarev-direct-cyclic-witness-relative-discriminant.md).

The exact inverse keeps three marks: the ordered power chain, its relative norm, and the separate ramification ledger. It is an incidence identity, not a proof of the abelian analytic hypothesis. A witness required to have absolute degree one still needs its own base-degree sieve; the inversion does not turn arbitrary primes of K into degree-one primes.
