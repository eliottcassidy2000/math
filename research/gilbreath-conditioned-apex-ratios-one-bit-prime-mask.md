# Conditioning resets the dyadic apex ratio: one fixed length reads any group

[Euler’s dyadic valuation test](https://github.com/eliottcassidy2000/abstract-structures/blob/8dd7d0260bbeda45ac0915fb063bf179b6cd122a/abstract-concepts/gilbreath-apex-ratio-dyadic-prime-count.md) saturates at finite precision when one uses unconditioned prefixes. A congruence condition on the palette b genuinely repairs that saturation. At one fixed palette length, a **single bit** of a conditioned density ratio reports whether any chosen group of candidate sites is prime. No primality knowledge or previously decoded sites are needed to prepare the congruence. This is a dictionary, not a faster primality algorithm.

Take P≥4 a power of two, M=P/4 and sites p_j=P+1−2j for 0≤j<M, spanning the odd candidates from P/2+3 through P+1. Use the last prefix address a=M−1, hence set the palette length permanently at n=P+3. For any subset S of the candidate indices, form the **odd** integer
```
D_S = lcm(p_j : j∉S), with empty lcm=1.
```
Among b divisible by D_S let δ_n(D_S) be the relative density of admissible palettes and δ_n^+(D_S) the relative density of admissible palettes that permit a nonzero apex. Then the ratio is a positive integer and
```
R_S = δ_n(D_S)/δ_n^+(D_S)
    = ∏_(j∈S, p_j prime) (4(a−j)+2),
v₂(R_S) = # {j∈S : p_j prime}.
```
The single bit R_S mod 2 is zero precisely when S contains a prime. Taking S as individual singletons is a nonadaptive one-bit-per-site read at *one fixed n*, without the original growing prefix valuation. Taking a larger group allows binary search for a prime if there is at least one.

## Why the conditioning does not accidentally erase a prime inside S

For each prime dividing D_S, the local CRT choice on b is fixed at zero, which is always admitted by both palette conditions. The corresponding relative local densities are both one and their ratio cancels. Other primes retain their original CRT factors, because b=D_S y is an invertible change of residue at every prime not dividing D_S. At modulus 2 the odd condition is unchanged.

Now a candidate *prime* p_j is greater than (P+1)/2. No distinct member of the candidate set can be a multiple of p_j: it is positive, odd, strictly less than 2p_j, and not equal to it. Therefore p_j divides D_S exactly when its own index was excluded. Composite candidates may force other small primes, but those have either an identical factor in numerator and denominator or lie outside the active ratio window. This proves the formula, including for complements with many composites and no factorization.

## Exact information cost of the reset

This is an OR query on the chosen group in the abstract mask model. If a mask is otherwise unrestricted and one insists on reading **only** mod 2, then M queries are necessary in the worst case, even adaptively. Run a decision tree on the all-ones mask. Unless a singleton {j} is tested on its path, the mask with just the j-th bit removed gives the same answers on that path: every larger nonempty group still meets a one. Thus all M singleton tests are necessary on that branch. For a mask known to be sparse, splitting positive groups gives an adaptive alternative, but no gain is claimed for computing the actual density oracle. The ratio must still be formed exactly before reducing; reducing the two separate densities modulo 2 is not defined in general.

The [Fermat bit](https://github.com/eliottcassidy2000/math/blob/b90648492bdadb3802987f1ec709a1aaf0d872a9/research/gilbreath-apex-density-ratios-read-fermat-and-prime-mask.md) is now recoverable at the same fixed n as all other sites by holding every other candidate in the guard modulus. This separation between physical reads and Boolean reports is analogous to the [full-route K44 distance frontier](https://github.com/eliottcassidy2000/math/blob/1b815352fdb7b787e95e58f7fa2f42cbdcc411d6b47235215dbf378e51/research/k-even-bipartite-rectangle-open-path-traversal-frontier.md); the [CRT self-guarded prime templates](https://github.com/eliottcassidy2000/math/blob/17cb4a524552eea2e088214e314dee9bbff74474/research/gilbreath-extremal-runs-self-guarded-at-both-ends.md) use divisibility constraints for a different purpose, certifying omitted sites. These densities count admissible palettes and do not bound the number of Fermat primes or prove any consecutive-prime occurrence.
