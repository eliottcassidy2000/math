# Earlier Fermat factors give an exact conic sieve for later factor gaps

**Status:** PROVED, necessary local tests and an exact CRT count; no new factor or primality certificate. Research checkpoint, 2026-12-10.

The question is whether there is a sixth Fermat prime beyond F₀,…,F₄, not whether F₆ is prime. See [Fermat Search's factor table](https://www.fermatsearch.org/factors/faclist.php). Write Fₙ=2^(2^n)+1.

## Factor-gap coordinate

Let n≥5, M=2^(2^(n−1)), B=2^(n+2), and Fₙ=uv be any positive factorization. Every prime q dividing Fₙ has ord_q(2)=2^(n+1), hence q≡1 mod 8. The supplementary law for 2 makes 2 a square mod q, so the same order divides (q−1)/2. Thus all divisors are 1 mod B. This is the classical Lucas restriction; see also [Conrad's Fermat-number notes](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf).

Put a=(u+v)/2 and b=(u−v)/2. Expanding uv≡1 mod B² gives a≡1 mod B²/2. The two B-multipliers of u−1 and v−1 have even sum, thus even difference, so B divides b. Since a>M and B² divides M, there is an integer c≥0 with
~~~
a = M+1+c B²/2,
(b/B)² = R_n(c) = 2M/B²+c(M+1)+c²B²/4.
~~~
Conversely, a nonnegative c with R_n(c) an integer square gives a positive factorization via a±B√R_n(c); it may be trivial. Modulo 3 the right side is c²+2c+2, hence c≡2 mod 3. Modulo 64 it is c for n≥6 and c+8 for n=5. Modulo 5 it is 4c²+2c+2 for even n and c²+2c+3 for odd n. The least simultaneous survivor of these three tests is 68 for even n and 17 for odd n (including n=5). In particular no factor pair has |u−v|≤2B√(68M) for even n or ≤2B√(17M) for odd n. This window is local, not a complexity claim.

Exact residue replay (Python 3):
~~~python
sq = {m: {k*k % m for k in range(m)} for m in (3, 5, 64)}
for K, A, C, expected in [(8, 1, 3, 17), (0, 1, 3, 17), (0, 4, 2, 68)]:
    def test(c):
        return ((c*c + 2*c + 2) % 3 in sq[3]
                and (A*c*c + 2*c + C) % 5 in sq[5]
                and (c+K) % 64 in sq[64])
    assert next(c for c in range(960) if test(c)) == expected
~~~

## Count the earlier factors' filters exactly

For each prime q dividing an earlier Fⱼ (0≤j<n), set s=cB²/2 mod q, an invertible change of scale. The order of 2 gives M≡1 mod q for j≤n−2, and M≡−1 for j=n−1. Since M²+1≡2 in both cases, the necessary guard b²≡a²−2 reads
~~~
b² ≡ (s+2)²−2  (j≤n−2)
b² ≡ s²−2      (j=n−1).
~~~
Both have the same number of survivors. On writing a as the first coordinate, the conic b²−a²=−2 has q−1 points: b−a ranges over nonzero elements, and b+a is then determined. For each a with two nonzero b values there are two points; each of the z_q roots of a²=2 contributes a single point. The number of surviving c residues is (q−1+z_q)/2. Here z_q=0 for q=3,5, and z_q=2 at every other earlier Fermat prime divisor by the Lucas restriction. The filters for distinct q and a power of 2 multiply exactly over a full CRT period. This is a statement about the parameter c, not about primality frequency in n or global integral squares. The earlier factors supply probes, not factors of the new target.

## Two typed connections and a next test

[The current growing-odd-modulus phase thread](https://github.com/eliottcassidy2000/math/commit/99b00874b2ec0927a7c0212b03d293cbe74bb710) prompted asking what odd filters survive on a dyadic coordinate. Here the uniformity is only over a complete CRT period, and comes from a split conic, not a Fourier mixing argument. A next test is whether incomplete character-sum bounds can give useful guarantees on intervals of the gap parameter shorter than that period. Until then, multiplying the local counts does not estimate such short windows.

There is also a precise finite connection to the [concurrent-line Jacobian boundary obstruction](planar_jc_smooth_divisor_jet_barrier_weil_20261210.md). Set r=2^(n+1) and h=x^r−y^r. For a prime q dividing Fₙ, the cyclic directions [2^j:1] for 0≤j<r are the r distinct marked lines modulo q, and q≡1 mod 2r. The gradient quotient is the same square monomial bank over C and over F_q: 0≤i,j≤r−2. On its degree window 0≤d≤2r−4 the radial correction multipliers (d+2)/2 are all units modulo q. The map preserves the finite graded obstruction and the radial eigenvalue window; it forgets the identity of the factor and makes no claim about exact formal integration in positive characteristic or detecting primality.
