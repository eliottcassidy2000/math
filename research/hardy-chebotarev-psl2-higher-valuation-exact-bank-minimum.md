# Optimal PSL₂ resolvent banks when the marked prime repeats

Let p≥61 be prime, T=(p−1)/2 and ℓ an odd prime divisor of T, with v_ℓ(T)≥2. For the [split local-pair slice](https://github.com/eliottcassidy2000/math/blob/06468777899123678a5ca051768cd78a27bffc87/research/chebotarev-psl2-general-prime-order-local-pair-minimal-resolvent.md), let q^a range over the full distinct prime-power factors of T.

* If T has at least two prime factors, the **least total degree** is (p+1) Σ q^a and the **least largest degree** is (p+1) max q^a. One bank attains both, using one Borel quotient of degree (p+1)q^a for each factor.
* If T=ℓ^a, both objectives have minimum p(p−1)/2, attained by the single nonsplit normalizer action. No bank of smaller actions works.

The slice is (C_d,C_k) and (U⋊C_d,U⋊C_k) for d|T, ℓ|d, k|d/ℓ, with U the translation group. This recovers the group pair, not the marked Frobenius generator, and asserts neither realization of all abstract local pairs nor any improved abelian estimate.

## Read the repeated marked prime through inertia

The [valuation-one bank theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0ec442a0d4c432edb1388c659fc003fbd466e05f/research/chebotarev-psl2-split-torus-exact-resolvent-bank-factorization.md) shows that a coset action of B_h=U⋊C_h, h|T, distinguishes cyclic rows and separates them from Borel rows, and for Borel rows it reads only d/gcd(d,h), k/gcd(k,h). These facts apply independently of v_ℓ(T). A purely Borel bank is sufficient exactly when gcd(T,h₁,…,h_b)=1. Indeed, to recover a q-adic coordinate one may choose an h_i not divisible by q. Conversely, for q≠ℓ dividing every h_i, Borel rows (d,k)=(ℓ,1),(ℓq,1) are indistinguishable. For q=ℓ dividing every h_i, the two rows **(ℓ²,1),(ℓ²,ℓ)** are indistinguishable. The point is that the repeated marked prime must now be read in the inertia coordinate, even when decomposition is held fixed.

Each observer clearing q pays index T/h divisible by the corresponding full q^a. Assign each prime power to one clearing observer. The product of distinct assigned prime powers is at least their sum (for two factors a,b≥2, ab≥a+b, and induction covers more); hence the required sum and maximum are lower bounds. One observer for each q^a attains both.

## Why non-Borel observers cannot lower the two prices

By the [subgroup bound used in the single-action result](https://github.com/eliottcassidy2000/math/blob/06468777899123678a5ca051768cd78a27bffc87/research/chebotarev-psl2-general-prime-order-local-pair-minimal-resolvent.md#the-nonsplit-normalizer-saves-a-factor-only-when-t-is-odd), every proper non-Borel-contained subgroup has order at most p+1, so its action has degree at least pT. A Borel-contained subgroup not containing U has order at most T and is no cheaper at these thresholds. Trivial degree-one actions carry no information.

When T has at least two different prime-power factors, Σ q^a≤5T/6: for a pair a,b coprime and ≥2, (a+b)/(ab)≤5/6, and adjoining c≥2 cannot increase the ratio because 1/(ab)+(5/6)/c≤1/6+5/12. The same induction works for larger products. Therefore (p+1)Σ q^a<pT. Any bank that competes for either optimum is necessarily purely Borel at the useful degrees, and the construction is globally sharp.

When T is a pure odd prime power, the nonsplit normalizer has order p+1 coprime to pT. Every D and I in the slice acts freely on its cosets, so the splitting reads |I| and [D:I] exactly. At any strictly smaller degree all useful observers are Borel. Such a bank would need h_i=1 to clear ℓ, yet B_1 has degree (p+1)T>pT. This proves the remaining two lower bounds.

For p=109 and ℓ=3, T=54=2·27: the best bank has degrees 220 and 2,970, total **3,190**, replacing the least single degree 5,940. For p=163 and ℓ=3, T=81 is a pure power, so degree 13,203 remains optimal even allowing a bank. This is the same CRT partition mechanism as valuation one, but the higher-valuation inertia collision changes which set of prime powers must be purchased.
