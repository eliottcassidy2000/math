# The full offset square cuts any interval down to O(sqrt H)

This continues the [three-neighbor offset sieve](https://github.com/eliottcassidy2000/math/blob/4a6a568a88e9096e89532d47e261e3ae28360b22/research/fermat-orientation-three-neighbor-odd-prime-sieve.md). Instead of only testing the offsets h≡−1,0,1, keep the entire marked relation b²=2Mh−h²+1, where n≥2, M=2^(2^(n−1)) and F_n=M²+1. The result is a uniform stronger cutoff on the number of survivors, not an existence theorem.

**Theorem.** For an absolute C, in any interval of real length H≥2, at most O(sqrt H) integers h pass the offset square test modulo every odd prime p≤C sqrt H not dividing F_n. All constants are independent of the interval's location and of n. Hence this bound applies to actual second-orientation offsets in such an interval.

Complete the square: b²+(h−M)²=F_n. At a good odd prime p the circle has p−χ_p(−1) ordered points; the number above a particular h is 2 except at the 1+χ_p(F_n) tangencies, where it is 1. (For the circle count, either split it as a product in two linear coordinates or count fibers of the norm from F_(p²).) There are exactly
```
nu(p)=(p−χ_p(−1)+1+χ_p(F_n))/2 ≤ (p+3)/2
```
surviving offset residues. This preserves the dependence on the actual M rather than retaining only the completed square's three special evaluations.

The exceptional primes can be removed at uniformly bounded cost in the larger sieve. At each divisor p of F_n the order of 2 is 2^(n+1), so enumerated in increasing order p_j≥j·2^(n+1)+1. There are at most 2^n+1 such primes by size of F_n. Monotonicity of log(x)/x for x≥3 bounds their total sum log(p)/p by
```
O(2^(−n) sum_{j≤2^n+1}(n+log(j+1))/j) = O(n²/2^n).
```
The good-prime sum Σ log(p)/nu(p), p≤Q, is therefore at least 2log Q−C₀ uniformly in n: use the Mertens prime sum, and the convergent loss Σ log(p)/p² from replacing p by p+3.

For completeness, apply [Gallagher's larger-sieve argument](https://www.impan.pl/en/publishing-house/journals-and-books/acta-arithmetica/all/18/0/97714/a-larger-sieve) (article also at https://matwbn.icm.edu.pl/ksiazki/aa/aa18/aa1819.pdf). If K≥1 offsets survive, sum log of the absolute difference over ordered distinct pairs; this is at most K(K−1)log H. Modulo p the number of pairs that coincide is at least K²/nu(p)−K by Cauchy–Schwarz. The product of the distinct good primes dividing each difference divides that difference. Hence K(Σ log(p)/nu(p)−log H)≤Σ log p−log H. Put Q=C sqrt H with C large enough to make the left parenthesis at least 1, and bound the numerator by O(Q). No primality of an offset is assumed.

Couple this with the [growing Mordell interval exclusion](https://github.com/eliottcassidy2000/math/blob/f63143534f1d700c3cc5229a6ea4469cce2d4aea/research/fermat-rational-ray-height-fence.md): near the axis there is first an empty interval, then any interval of width H has at most O(sqrt H) finite-test survivors. This is compatible with no second orientation; it does not rule out a sixth Fermat prime.
