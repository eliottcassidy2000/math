# Arbitrary finite upper sign words above a seed-free least Erdős–Straus residual

[Euler’s decoration theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/22621941544d5f810a03ceb307b0b07a79631e20) glues arbitrary fresh prime **successes** above a fixed least residual in the [uniform Dickson construction](https://github.com/eliottcassidy2000/math/commit/fabce8bd7849033a16e4db067965998edcbee826). The new extension prescribes **failure marks too**, and amplifies k positive marks to 2^k distinct successful rows. All these infinitudes are conditional on Dickson, not on a verified simultaneous prime input.

**Theorem.** Fix one first-stage parameter q and its least residual m=Rq in that construction, and fix any finite binary word. For arbitrarily large Y one can choose an ordered list of fresh prime residuals in (Y,2Y), with every prime s≡3 mod 4 and s≡1 mod q, such that infinitely many inputs p≡1 mod 840 have least successful residual m and realize the entire chosen sign word on that list. In fact every list satisfying these conditions works once Y>m+1. If the list is chosen inside a sufficiently narrow fixed multiplicative band and the word has k positive marks, at least 2^k distinct successful residuals above m can be prescribed using the same k success congruences. The unmarked outputs are not classified.

## Sign registers and the uncharged primes

Let S be the positive marked primes and F the negative marked primes. Put P≡−1 mod s for each s∈S and P≡1 mod a for each a∈F. These are fresh CRT conditions, leaving the original q² valuation assignments unchanged. The largest possible testing prime that could be excluded solely by the number of affine forms is their total count K, including P, the lower-row cofactors, and one new cofactor per a∈F. There is at most one old cofactor per lower offset ≡3 mod 4, and the new primes in (Y,2Y) are also ≡3 mod 4. Thus K≤1+⌊(m+1)/4⌋+⌈Y/4⌉<Y for large Y. One can therefore freeze all unmarked primes ≤K without touching a signed prime; omit q, which retains its own residue. The short interval and prime congruences can be achieved for any finite length by the prime number theorem in the fixed progression modulo 4q.

Let L be the original neutral modulus enlarged by those small unmarked primes. Let E be its prime support, which is disjoint from q and every prime in S∪F. For a negative mark a define
```
F_a = the E-supported part of (a+1)/4,
T_a(P) = (P+a)/(4 F_a).
```
Enlarge the powers of primes already in L so that all these forms are integral when P=1+Ln, and the valuations of P+a at every prime in E stay exactly those of a+1. In particular T_a is a unit at every prime in E. This step is important: requiring the entire X_a to be prime would fail if an old neutral prime already divides (a+1)/4. Instead impose primality only on T_a.

## Why the signs and least residual coexist

At a negative mark a, X_a=F_a T_a, the fixed factors have Jacobi symbol +1 by the neutral-phase argument, and T_a≡(4F_a)⁻¹ mod a also has symbol +1. Both exits now ask for −1 since P≡1 mod a. Neither is possible. At a positive mark the translated exit succeeds immediately because −P=1 mod s.

The old lower cofactor checks still work at q. For new failure forms at q we have P+a≡a−4t≡1−4t≠0, and q does not divide the denominator 4F_a. At a signed prime s, all cofactor denominators are units. Lower forms have P+b≡b±1 with 3≤b<m<s and are nonzero. For a new miss a, the only possible problem would be a≡1 mod s at a positive s, or a≡−1 mod s at a negative s. The interval excludes both: distinct odd primes in (Y,2Y) cannot differ by one, and their sum relations at ±1 cannot reach 2s or 2s−1 in the required congruence (more directly, 2s>2Y, so 2s+1>2Y and 2s−1≡1 mod 4 whereas a≡3 mod 4). At the miss's own prime its numerator is 1. The input P is always a unit at the signed primes.

At primes in E the old forms retain their local checks, and the new T_a are units by construction. At any remaining testing prime, aside from q and the signed primes, both the progression step and every denominator are units, so at most K roots are excluded at a prime >K. The affine forms have distinct rational zeroes (−a or their lower counterparts), and the input is also included. Dickson therefore supplies infinitely many inputs. Their original m stays least, by exactly the earlier certificates.

The signed admissibility check gives a useful larger-bank rule: once all upper prime factors are fresh and above K, require coprime supports between positive and negative moduli, avoid missing residues a≡1 at positive-support primes and a≡−1 at negative-support primes, and retain the q-avoidance phase for every miss. This is a directed signed compatibility condition, not a requirement that all ports be equally spaced.

## Exponential positives with no extra CRT conditions

Choose the whole marked list in a narrower band \((Y,(1+\epsilon)Y)\) with \((1+\epsilon)^k<2\), and Y large compared with k. The k positive primes all divide N=(P+1)/2, and each is 3 mod 4. Every product d over an odd-cardinality subset is therefore 3 mod 4 and divides N. The [two divisor companion identities](https://github.com/eliottcassidy2000/abstract-structures/commit/727758a17595b8146a4138d166b9b4e646d7393c) give success at d **and** 2d+1. There are 2^(k−1) distinct d’s when k≥1. These two lists are disjoint for this bank: for a fixed odd subset size j, the first list is below 2Y^j and the second above 2Y^j; the second is still below Y^(j+2) for large Y. Thus exactly 2^k named rows succeed, all above m, without adding a single primality form for those rows. They cannot accidentally be negative marked primes by the same size comparison. This is an engineered complement to the typical divisor-count result, not a claim about arbitrary inputs.

The register borrows distinct ideas from [signed sieve residue covers](https://github.com/eliottcassidy2000/math/commit/295badfa7d0a3553a3a9e7bf864c3f6871e16f54), [Sierpiński signed-row packing](https://github.com/eliottcassidy2000/math/commit/ffc42147193fcba06ac9844794e045b3b405e082), and [the third-slot tournament reader](https://github.com/eliottcassidy2000/math/commit/945644f820e2c9dcaca901206fffc73e3da5ad56): preserve sign witnesses, keep factor supports local, and charge new form constraints separately from positive hits.
