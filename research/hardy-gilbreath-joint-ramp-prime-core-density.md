# Direction and the prime-core density of joint ramp shifts

Use the shared criterion independently obtained in [Riemann's signed-shift note](https://github.com/eliottcassidy2000/math/blob/12fc97a65d93fa07ea0de95e8b771cb94b711729/research/riemann-gilbreath-elliptic-joint-ramp-shift-classification.md) and [Hardy's local table](https://github.com/eliottcassidy2000/math/blob/f104bb683d418f79008604ab5731dd1e160ce45d/research/hardy-gilbreath-joint-ramp-shift-classification.md). An even displacement s=2k must pass the eight small primes through 23, and no prime congruent to 3 mod 4 may divide 2s+5.

**No negative shift** passes: if k≤−2, |4k+5| is 3 mod 4, so it has a prime divisor 3 mod 4. The remaining k=−1 fails at p=3. This is a global directional distinction, not just a check at small absolute displacements.

**Counting the prime-core subfamily.** The number of passing positive s≤D for which 2s+5 itself is prime is
```
(143/1920 + o(1)) D/log D .
```
In the [explicit small table](https://github.com/eliottcassidy2000/math/blob/f104bb683d418f79008604ab5731dd1e160ce45d/research/hardy-gilbreath-joint-ramp-shift-classification.md#exact-small-gates), remove at each p the residue k for which 4k+5=0 mod p; it can contribute at most the one prime p. The remaining counts in prime order are 1,2,3,8,11,13,18,22. By CRT these give 2,718,144 reduced classes for 4k+5 modulo 4W, where W is the product of the eight small odd primes. At the 4-slot the core is 1 mod 4, and at every odd slot multiplication by 4 is invertible. Euler's totient of 4W is 72,990,720. The classical prime number theorem in these fixed progressions, for cores up to 2D+5, yields 2×2,718,144/72,990,720 = 143/1920. Conversely each prime in those reduced classes is 1 mod 4 and has no inert factor, so it gives a passing shift.

This asymptotic counts only the prime-core subfamily, not admissible shifts with composite cores and not actual prime starts. The trace criterion is for a marked Paley neighborhood, not for rational rank.
