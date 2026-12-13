# Shortest reset cone: forced valuations and the two smallest prime spans

[Fermat independently verified](https://github.com/eliottcassidy2000/math/commit/783d3bf55d4f2e32a23e9fee1967b82b3d0c6542) the descending prime-gap packet for the [optimal dyadic reset](https://github.com/eliottcassidy2000/math/commit/461d240a38d7ae30a494321ef9dd4629e6bc3081). Apply [the atlas's divisible-wall test](https://github.com/eliottcassidy2000/abstract-structures/commit/3d9506ef604a607626d29503e91c2c144f5c5415) separately to every prefix of its marked driver, rather than retaining only the gcd of the whole wall.

**Theorem.** Put Q=2^k. Any k-entry top half-gap row b realizing a k-step reset from all heights 0,…,Q has v₂(b_i)=k−1−i for i=0,…,k−1. The smallest total raw gap span is 2Q−2, uniquely attained by the descending dyadic row. For k≥2 the next attainable span is 2Q+2, again attained uniquely: change only the last raw gap, from 2 to 6. Both are admissible prime patterns.

**Proof.** The time-optimal driver itself is unique by midpoint rigidity. Its left wall is d_i=2^(k−1−i). Fix i and reduce modulo m=2d_i. The first i wall entries vanish mod m. Working from depth 0, they force b_0 through b_(i−1) to vanish mod m: once earlier inputs vanish, the marked rightmost input is the only nonzero candidate in its cone, and taking absolute differences along that edge only changes its residue by a sign. At depth i this gives b_i≡±d_i=d_i (mod m). Equivalently this is the marked Pascal comparison after dividing by d_i, with the coefficient of the rightmost input always one; the mark is not quotiented by the unmarked K4 symmetries. Therefore every half-gap is an odd positive multiple of d_i. Summing gives the unique minimum. Excess half-span is a nonnegative sum of multiples 2d_i; its smallest positive candidate is 2, possible only at the last position. Changing the last half-gap 1 to 3 leaves the first difference row unchanged because the penultimate half-gap is 2.

Relative to the first prime the minimum row uses offsets 2Q minus successive powers of two, down to 2, and the next row replaces the last offset 2Q−2 by 2Q+2. Each avoids residue 2Q modulo every odd prime and all offsets are even. Either pattern can be forced to consist of successive primes conditionally on the prime-tuples conjecture using the same CRT guards as the original reset note. The theorem asserts minimality among *shortest-time* cones at a power-of-two cap, not among arbitrary longer cones.

**Replay.** Sieve all primes up to 10,000,000 and scan consecutive blocks against raw gaps [2^k,2^(k−1),…,4,6]. First witnesses for k=2,3,4,5 are respectively:
- 19, 23, 29;
- 491, 499, 503, 509;
- 6883, 6899, 6907, 6911, 6917;
- 2709611, 2709643, 2709659, 2709667, 2709671, 2709677.

No such block was found for k=6 through 9 below that cutoff. At cap 32, this is a second certified form of the local reset: span 66 versus the original span 62. Neither proves that a reset reaches the fixed Gilbreath wall, or that it stays reset on the actual prime row.

```python
N = 10_000_000
composite = bytearray(N+1)
for x in range(2, int(N**0.5)+1):
    if not composite[x]:
        composite[x*x:N+1:x] = bytes([1])*((N-x*x)//x+1)
primes = [x for x in range(2,N+1) if not composite[x]]
for k in range(2,10):
    gaps = [2**j for j in range(k,1,-1)] + [6]
    hit = next((primes[i:i+k+1] for i in range(len(primes)-k)
                if all(primes[i+j+1]-primes[i+j] == g
                       for j,g in enumerate(gaps))), None)
    print(k, hit)
```
