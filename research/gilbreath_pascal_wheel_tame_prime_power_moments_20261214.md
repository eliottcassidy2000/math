# Every collision moment at tame Pascal wheel primes

Use the [symmetric-monodromy wheel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/fe59e388c1570f1db7608e645459db96f2ac70b4/abstract-concepts/gilbreath-pascal-wheel-symmetric-monodromy.md), the [cubic collision readout](https://github.com/eliottcassidy2000/math/commit/6e841f7194ed667b44e1a62fd5c34f49f377dc7a), and the [marked dyadic cubic](https://github.com/eliottcassidy2000/math/commit/d14ac982237fe3d32443f63a16c91eff55ab32b3). The tame origin in x^n(x+1) has an exact power-map multiplicity; combining it with the simple sheet gives all moments, not just the image size or two-point collisions.

Take n≥2 and F(x)=x^n(x+1). First assume p∤n and mark x≡0 mod p. At exponent e≥1 let K_e(y) count its preimages. Put g=gcd(n,p−1). At y=0 mod p^e, K_e(0)=p^(e−ceil(e/n)). At a nonzero y, preimages exist exactly when v_p(y)=nt for an integer t≥1 and the leading unit is an nth power mod p. The multiplicity is g·p^((n−1)t). Indeed x=p^t u gives normalized map u^n(1+p^t u); its derivative at every unit is congruent to n u^(n−1) mod p and is nonzero. Every residual root lifts once, and the source has (n−1)t extra digits. The marked density relative to the zero target class is (p−1)/[g(p^n−1)].

Consequently, for any integer h≥1, the sum of the h-th powers of the marked multiplicities over all targets is
```
A_h(e) = p^[h(e−ceil(e/n))]
       + g^(h−1)(p−1)p^(e−1) Σ_{1≤t, nt<e} p^[((h−1)n−h)t].
```
For each t there are (p−1)p^(e−nt−1)/g values at that valuation, each with the fixed multiplicity above. In particular A_1(e)=p^(e−1).

**Full fiber histogram when p divides n+1.** Then p∤n, and F'(x)=x^(n−1)((n+1)x+n) has no zero residue except x=0. Let s_b count nonzero residue-field sources with output b. Each such source fills every lift of b exactly once. At b=0 there is exactly one of them, namely −1. The full multiplicity over any even or odd prime-power modulus in this case is s_(y mod p)+K_e(y). For ℓ≥1 the sum of its ℓ-th powers is therefore
```
p^(e−1) Σ_{b mod p} s_b^ℓ + Σ_{h=1}^ℓ binom(ℓ,h) A_h(e).
```
The correction comes entirely from the zero class, where s_b=1. In particular every occupied residue mod p still fills all its lifts. The collision correction after dividing by p^(e−1) grows linearly for n=2 (the annulus exponent vanishes), but at scale p^((1−2/n)e) for n>2, up to bounded positive factors depending on e mod n. The zero-target term gives the matching lower order; the annulus sum is bounded by its last term times a geometric constant. For p=2 and n odd the whole unmarked image consists of the even values, but the marked image only sees valuations divisible by n. The quartic n=3 reaches exactly 1/7 of the even target mass. Exact two-point counts matched at 74 prime-power levels over p=2,3,5,7 with n=2,3,4,5,6,7 and p|n+1.

This is a lifted wheel statistic, not evidence that the polynomial values or an offset tube are prime. At p|n the derivative test used on the normalized unit fails; the dyadic cubic, with its two critical sheets and exceptional mod-8 unit, is a separate calculation.
