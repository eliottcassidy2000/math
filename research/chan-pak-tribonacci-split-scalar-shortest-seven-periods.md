# The split cubic scalar clock and the exact shortest seven-adic periods

The [forced cube identity](https://github.com/eliottcassidy2000/math/blob/62a8ca0ac3df9e8982195b01f43ac339101e46ba/research/chan-pak-tribonacci-cubic-norm-one-factor-three.md), (θ²−θ)³=2θ, also gives a scalar clock at split primes. At p=7 it shows that the three state phases in each 48-step packet are copies at the projective level, and gives a genuinely shorter modulus for the whole valuation read.

## Scalar clock in any squarefree residue algebra

Assume p≠2,11, so the cubic discriminant −44 is nonzero, and let f be the least common multiple of the degrees of its irreducible factors modulo p. In the product residue algebra every component lies in F_(p^f). Because θ and γ=θ²−θ are units, if 3 divides p^f−1 then
```
θ^((p^f−1)/3) = 2^(−(p^f−1)/3) · 1 .
```
Indeed γ^(p^f−1)=1 and γ³=2θ. Thus the displayed stride is always *projectively* trivial; it need not be trivial on the state. If the cubic has a linear factor and p≡1 mod3, θ is a cube in the norm-one residue torus exactly when 2 is a cube in F_p: sufficiency uses the scalar cube root of 2 with norm 2, and necessity follows by evaluating the cubic identity at a linear factor. In the 1+2 factorization, the norm-one torus is cyclic of order p²−1; when 2 is not a cube, the order of θ contains its full 3-primary factor. This separates the norm-one identity at irreducible primes from the scalar rotation at split primes.

## Remove the scalar before lifting at seven

Here f=2 and θ^16=2^(-16)=4 modulo seven. Let ζ∈Z₇ be the unique cube root of unity reducing to 4 and set S=ζ⁻¹ C¹⁶ in the cubic companion frame. Then S≡I mod7 and S³=C⁴⁸. For any base phase v_s on a 16-step clock,
```
f_(s+16t) = ζ^t · (S^t v_s)_1 .
```
The omitted scalar is a unit and cannot change any divisibility read. Binomial powers of S therefore make every divisibility indicator modulo 7^k periodic with period dividing **16·7^(k−1)**, not merely 48·7^(k−1). The previously computed class counts divide by three on this shorter modulus.

More explicitly, after dividing the Hamilton count by the two independent rotations (49), the numbers of classes on the shortest modulus are:
```
precision       interval–interval   mixed   Paley–Paley
k=1                      4            4          4
k=2                      3           10          3
k≥3                      3           17          3
```
At the high precisions the mixed case consists of three regular branches and **two**, not six, singular branches on the projective clock. The two singular branches each appear at seven subphases of the displayed common modulus; the 48-step description multiplies all these counts by three.

## These periods are minimal, not just sufficient

A smaller period dividing the displayed one would repeat its root set a number of times dividing both that period and its root count. For root counts 3 or 17 the gcd with 16·7^(k−1) is one, excluding any smaller period. The mixed count ten at k=2 only allows a halving, which would shift its reduction mod 16 by eight. Its root phases reduce to {2,3,8,15} mod 16, not invariant under that shift. The same check at k=1 excludes all proper divisors of 16: the respective initial phase sets are {4,11,14,15}, {2,3,8,15}, and {3,6,7,12}, none invariant by eight. All phase sets and lifted counts are from the [equal/mixed clock audit](https://github.com/eliottcassidy2000/math/blob/bafd5df86fb2f312563fb8b842a6455bd18ccb0e/research/chan-pak-uniform-return-mixed-seven-adic-branch-splitting.md).

As a consequence, the seven-adic valuation vector now has visibly coprime finite periods to the ternary valuation vector (13·3^r) and to the [five-adic vector](https://github.com/eliottcassidy2000/math/blob/043f77ce2bed919333700d353eecbde17a3063ae/research/euler-chan-pak-uniform-return-five-adic-split.md) (31·5^r), jointly. The previously observed balance across the apparent shared s mod 3 digit was exact scalar periodicity, not a separate statistical effect. This is a deterministic phase law, not prime-cofactor coverage.
