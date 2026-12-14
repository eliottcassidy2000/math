# The exact divisibility criterion for one odd Schur stratum

Let d>1 be odd with ord_d(2) odd. Put Q_d=(Z/d)^×/⟨2⟩. A Schur edge is three distinct classes containing a,b,a+b. **Q_d has a perfect Schur matching if and only if 3 divides |Q_d|.** In fact every nontrivial cubic character on Q_d supplies a translational matching. This includes the case in which every cube root of unity modulo d already belongs to ⟨2⟩, so multiplying by a cube root cannot itself partition Q_d.

This uses the [same-unit lift](https://github.com/eliottcassidy2000/math/blob/1ab02759b9397772385581746e1c7b3b43b4c429/research/satake_mixed_prime_schur_orbit_lift_and_delayed_doubling_20261214.md) and extends the [cube-root packets](https://github.com/eliottcassidy2000/abstract-structures/commit/e1430a64abcae7b627bdad425bff0649ca3315fe). The archived [joint CRT denominator calculation](https://github.com/eliottcassidy2000/math/commit/13a5495fc2a79d95cbe0440be88a82d51611b67b) motivates retaining the whole comparison character while allowing one coordinate to supply the needed variation.

## One local coordinate realizes all nine color pairs

Let p≥19 and η a cubic character of F_p^×. For any prescribed cubic colors u,v, count t≠0,−1 with η(t)=u and η(1+t)=v. Expand both indicators with the three character powers, extending even the trivial power by zero at zero. The principal term in nine times the count is p−2. Four terms with exactly one trivial character have magnitude 1 (each is a complete nontrivial sum with one nonzero summand removed). Two terms with nontrivial inverse characters have magnitude 1: substitution x=−t and then y=x/(1−x) reduces the Jacobi sum to a nontrivial sum omitting −1. The remaining two terms have magnitude √p: they are the Jacobi sums for (η,η) and (η²,η²) up to unit phases. Use the [classical Jacobi/Gauss identity in Weil's original paper](https://doi.org/10.1090/S0002-9904-1949-09219-4): when neither character nor their product is trivial, J(α,β)=G(α)G(β)/G(αβ), and each Gauss sum has modulus √p. Thus every cell has count at least (p−8−2√p)/9>0.

## Pass from local freedom to global packing

Necessity is counting. For sufficiency a nontrivial quotient character χ:Q_d→μ₃ exists by finite abelian group structure. Regard χ as a character of the units, trivial on 2. Since d has odd doubling order it is prime to 3. At p^e||d every cubic character therefore factors through mod p (the reduction kernel has p-power order). A nontrivial local component requires p≡1 mod 3. Below 19 the only candidates are 7 and 13. The latter is absent because 2^6≡−1 mod 13. At 7 the residue of 2 has order 3 and any nontrivial cubic character is nontrivial on it. So χ cannot be supported only at 7: at least one nontrivial local component has p≥19.

Write χ=ηχ_rest with η on that chosen prime-power factor. On every other factor fix t=1. Then χ_rest(t)=1 and χ_rest(1+t)=χ_rest(2). On the chosen factor choose the local colors η(t)=ω and η(1+t)=ω²/χ_rest(2) by the nine-cell bound, and lift by CRT. All of 1,t,1+t are units; their three global colors are 1,ω,ω². Multiplying the Schur triple (1,t,1+t) by each class of ker χ covers each color fiber once. This is a coset transversal, not an assumption that χ splits or that a suitable order-three element in the ring survives in Q_d.

## Exact examples and scope

At p=919, ord_p(2)=153: 2^153=1, 2^51=52 and 2^9=512 modulo p, so neither prime factor of 153 can be removed. The orbit quotient has size six, but the primitive cube roots are already powers of 2. Nevertheless 1+10=11 works: 10^306=52 and 11^306=866 modulo p, while 2^306=1. The [short-hop packing theorem](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) consequently gives exactly (m−1)/2 routes at terminal gcd 919 for either hop cap. For each d>1 with odd doubling order, whether its unit stratum tiles is decided by
```
sum_{p|d} v3(p−1) > max_{p|d} v3(ord_p(2)).
```
This follows by CRT and the local p-power order lift; in particular the test depends on the radical, not the exponents. If every odd stratum passes, the exact cap-three and cap-four count is (m+1)/2−O(g)/6. Failure for one stratum is *not* an obstruction to a sharp combined packing: [the gcd 511 replay](https://github.com/eliottcassidy2000/math/blob/091c29fd9ec6207a6bf38ce9dc0990116e20bf13/research/mixed_cube_root_schur_packets_and_gcd511_sharp_20261214.md) uses cross-stratum triples. No conclusion about Satake parameter realization or an absolute shtuka is implied.

Replay: for each prime p≡1 mod 3 with 19≤p<3000, enumerate 1≤t≤p−2 and store (pow(t,(p−1)//3,p), pow(1+t,(p−1)//3,p)). Each of the 207 tested primes yields all nine cells. The analytic bound, not the census, proves the assertion.
