# Antipodal repunit powers: no new fibers in even bases, and the exact odd-stride dyadic anomaly

2026-12-22. Complements Euler's [antipodal sum-tape fibers](https://github.com/eliottcassidy2000/math/commit/0b43485fee95af61f270dccbf6710b89171d4e3d), the sharp [ternary incompatibility](https://github.com/eliottcassidy2000/math/commit/c1d83568b2f667e4749524dfdf4b3c99951f3dfa), and the [all-order ordinary repunit fiber theorem](https://github.com/eliottcassidy2000/math/commit/26e947df7880bcfd10e5b824d1b8509c0969db43).

Let C_b be the base-b binary digit set (digits 0,1), b>=4. Its difference set is exactly the signed {-1,0,1} digit set. Write B=b^h, M=B+1. We ask if multiplying by M to a higher power creates new equal-image pairs in C_b.

## Radical rigidity including both equality endpoints

For a signed difference z, z+1/(b−1) is a base-b digit tape in {0,1,2}, lying in [0,2/(b−1)]. Every shifted tail of this latter tape stays in that interval. If its reduced denominator q is coprime to b and a repeated prime p produces a new clock wrap, the marked orbit contains an equally spaced p-grid, as in the [decimal radical clock theorem](https://github.com/eliottcassidy2000/math/commit/cd7639d0ffc9baf75fd7eb4cc1d1d76d47bbb7c7). The shortest arc containing such a grid has length 1−1/p. For b even>=4, p>=3 and our width <=2/3; for b odd>=5, p>=2 and width <=1/2. The only equality cases b=4,p=3 and b=5,p=2 cannot wrap either: the grid would have to contain the interval endpoint zero, impossible for a nontrivial reduced rational with q coprime to b. Thus full period equals radical period for these signed differences in EVERY b>=4, not only strictly narrower alphabets.

## Powers of a reflected repunit

Suppose x,x'∈C_b satisfy M^k(x−x')∈Z; put z=x−x'. The denominator of z+1/(b−1) is supported on primes of M or b−1. Each such prime has multiplicative order dividing 2h. Radical rigidity forces the full period to divide 2h, hence the denominator of z divides B²−1. Its originally prescribed prime support is only M.

For **even b**, gcd(B−1,M)=1; therefore z's denominator divides M already. Hence multiplication by M^k has **exactly the same fibers as multiplication by M**, for every k>=1. The argument works as well when the multiplier is M times any positive integer supported on the primes of M. In particular the largest 2^h-fiber and all smaller pinned sum-tape fibers are unchanged in every higher reflected-repunit power.

For **odd b**, put v=v2(B−1), L=(B−1)/2^v. The only possible new denominators are the extra factors of 2: every z must have denominator dividing 2^v M. Thus the entire power tower stabilizes once the available exponent of 2 reaches v2(M)+v. There is an explicit finite signed-word criterion for the possible earlier or later stabilizer.

The signed series of z is unique (first differing coefficient has magnitude >=1, subsequent coefficient differences at most 2, with 2/(b−1)<1). Since b^(2h)z≡z mod1 and the signed interval has width less than one, its digits are periodic of period dividing 2h. So
```
z=(A0+B A1)/(B²−1),
```
where A0,A1 are length-h signed integer words. Cancellation of the primes in B−1 not dividing M means exactly L | A0+A1. Conversely any such pair yields a rational signed difference supported on M, and every signed word integrates to two binary tapes. The exact additional 2-depth beyond M is max(0,v−v2(A0+B A1)), where v2(0)=infinity. This is a finite explicit criterion on the named two half-words, not merely a denominator bound.

## Exact odd-stride dichotomy

For odd h, v2(B−1)=v2(b−1) by LTE. If b−1 is not a power of two, its odd part is at least three. Consequently
```
|A0+A1| <= 2(B−1)/(b−1) < L.
```
Hence L | A0+A1 forces A0+A1=0. The signed tape is antipodal across the two half-words, and z has denominator dividing M. As in even bases, **no new fibers appear at any power**.

If instead b−1 is a power of two (Fermat-shaped radix, with no primality assumption), the maximal dyadic anomaly actually occurs for every odd h. Take A0=1+b+...+b^(h−1), A1=0. Then
```
z=1/((b−1)M).
```
The word is legal, has denominator supported on M, and attains the full extra v=v2(b−1) depth. Thus the fibers do grow beyond the first power and stabilize at exactly multiplier 2^v M (in the power tower, the first k such that k·v2(M)>=v2(M)+v). For b=5,h=1, M=6, the difference 1/24 gives new fibers at M^3 but not M^2. For b=7,h=1, no anomaly.

For even h the finite condition L|A0+A1 above is exact but the simplified Fermat-shaped criterion need not hold. For instance b=7,h=2, B=49,M=50,v=4,L=3: take A0=1,A1=8 (both signed two-bit words), yielding odd A=393 divisible by L. It attains the full extra four dyadic steps. All odd-prime clocks nevertheless remain fixed.

This explains the odd/even distinction as an actual 2-adic comparison obstruction, not an arbitrary axis naming. Decimal and base four are on the fully rigid reflected side. Base three is outside the radical interval argument and has the distinct pairwise-versus-common-lift obstruction from Euler's result.

## Three archive splices
- [Beal order-three ledger and two-cover mirror](https://github.com/eliottcassidy2000/math/blob/main/research/beal-order-three-number-ledger-and-two-cover-mirror.md): two mirror maps have a common lower-degree source; the plus/minus comparison here shares the same 2h-word and only a dyadic quotient can survive the mirror.
- [Absolute-shtuka reciprocal margin and base-four phase](https://github.com/eliottcassidy2000/math/blob/main/research/absolute_shtuka_reciprocal_margin_base_four_phase_20261215.md): the radix-four phase keeps a comparison exact rather than applying a continuous approximation. Here b=4 is the first even radix for which signed radix rigidity survives the endpoint case.
- [Semilinear tournament converse dyadic ratio census](https://github.com/eliottcassidy2000/math/blob/main/research/semilinear-tournament-converse-dyadic-ratio-census.md): odd and dyadic parts have distinct converse obstructions. The antipodal power kernel now gives a concrete arithmetic analogue: odd primes never add a new fiber, only the actual 2-adic overlap can.

No claim of a Fermat-prime cutoff or a proof of pi digit frequency.
