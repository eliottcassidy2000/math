# Fourier signed-divisor reachability extends the attainable-row count to logarithmic numerators

**Theorem (in the fixed +1 prefix model).** Put U=log log K. Uniformly for 4 <= m <= (log K)^(1/10000), the number A_m(K) of row indices Y<=K attainable as a first Type II row for infinitely many input primes satisfies

    A_m(K) = (1+o(1)) (m/phi(m)) [sum_{1<=s<m, (s,m)=1} 1/s] K/log K.

This extends the [growing-numerator helper sieve](https://github.com/eliottcassidy2000/math/blob/d9e612bda81ebb67c3b50468e86a6b27cfaaa742/research/erdos_straus_fixed_prefix_count_uniform_growing_numerators_20261214.md). The key is not to ask for the single residue -1 as a prime factor: use the whole collection of ternary choices to synthesize every residue. No removal of the fixed-prefix assumption or first-hit distribution over input primes is claimed.

## Fourier certificate: all residue targets from the same factors

For a prime letter q>m and unit cofactor s<m, put Y=(sq+1)/m. The [primitive-terminal criterion and signed divisor model](https://github.com/eliottcassidy2000/math/blob/6110e9b2489a850b74ca9657ab48874b7ba33554/research/erdos_straus_full_prefix_all_numerators_subgroup_sieve_20261214.md) say that a signed divisor ratio equal to -1 modulo s suffices. Work in G=(Z/sZ)^*. For each nonprincipal character chi, let B_chi be the classes with Re chi <= 1/2. At least a third of the classes lie in B_chi: the average real part is zero, and off B_chi it is >1/2, while on B_chi it is >=-1.

For each distinct prime factor l of Y used, independently assign it to neither side, the numerator, or the denominator. The resulting ratio law has chi coefficient multiplied by (1+2 Re chi(l))/3. In B_chi the modulus of this factor is <=2/3; elsewhere it is <=1. Thus if every nonprincipal chi sees >floor(U/1000) distinct factors from its B_chi, each Fourier coefficient has modulus <=(2/3)^(floor(U/1000)+1). The sum over all nonprincipal chi is <1, since |G|<=exp(U/10000). Fourier inversion then gives strictly positive mass at every target, including -1. Assigning only one copy of each distinct prime guarantees coprime numerator and denominator with product dividing Y. Cases s=1,2 are automatic.

## Sieve a deficient character, not a deficient residue

Write X=(mK-1)/s, so K<=X<=mK, z=K^(1/(100U)), k=floor(U/1000), and R=K^(1/4). For a fixed chi, remove q<=z at negligible cost, and consider a deficient q for which at most k distinct prime factors l<=z of Y lie in B_chi. Omit throughout primes dividing 2ms; the certificate uses only the remaining primes. Let d be the squarefree product of the selected factors in B_chi with l<=z. Then d<=z^k<=K^(1/100000), and q lies in a single reduced class modulo m and a single class modulo d by sq≡-1. Its progression parameter ranges over O(X/(md)) integers. For primes l<=z outside 2msd there is one forbidden class q=0, plus a distinct forbidden class sq+1=0 for l in B_chi.

Apply the [arithmetic large sieve and Euler-product truncation](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) at R, as in the fixed-cofactor proof. Its numerator is O(X/(md)+R^2)=O(X/(md)). In the full denominator product the random squarefree expansion chooses each prime with probability nu(l)/l, where nu(l) is the number of forbidden classes. Consequently the mean log size is O(log z)=o(log R), and at least half of the Euler-product weight is below R. The ordinary Mertens product provides order log z, before omitting the primes in 2msd; the helper product provides at least exp(U/4), before omissions, as shown next. Omissions cost exp(O(log U)): the number of distinct primes dividing 2msd is O(U) because log(ms)=O(U) and d has at most k factors. Their reciprocal sum is O(log U) by comparison with the harmonic sum. Thus the bound for fixed d is

    O( X/(md log K) * exp(-U/4+O(log U)) ).

For the helper sum, apply [Siegel–Walfisz in the range s<=log t](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=29) on exp((log K)^(1/100))<=t<=z. Partial summation in the classes B_chi gives their fraction of the log-log interval plus o(1), uniformly even after summing over <=s classes: the standard exp(-c sqrt(log t)) error makes this summation negligible at the lower endpoint. That interval has length (99/100)U-O(log U). The fraction >=1/3 therefore gives at least U/4 for large K.

The sum of 1/d over d with at most k selected primes is bounded by sum_{j<=k}(U+O(1))^j/j!, which is <=exp(U/100) for large K by the factorial bound. Union over the at most exp(U/10000) characters gives a relative error O(exp(-U/5)) compared with X/(phi(m) log K); polynomial factors in U are absorbed. Adding the q<=z contribution does not change the uniform relative o(1). The sieve detects signed-divisor compatibility, not the probability that input primes first enter at this row.

## Count the distinct rows

Siegel–Walfisz applies again to q in its one reduced class modulo m and log X ~ log K uniformly. Each s contributes (1+o(1)) X/(phi(m)log K) compatible prime letters. Different large letters cannot correspond to the same row, because the other factor s is smaller than m. The [cubic terminal cutoff](https://github.com/eliottcassidy2000/math/blob/97a072c14d046b251e91e0929b518bd4eac8a0b4/research/erdos_straus_full_prefix_all_numerators_cubic_cutoff_lucas_20261214.md) leaves O(m^2) small rows and, only at m=5, a square lane of O(sqrt K) rows; both are uniformly negligible. Sum over the full harmonic mass, without dropping any large-cofactor range.

The method preserves the marked multiplicative phase: it uses locations of prime factors before subtracting or multiplying divisors. A raw count of distinct factors would not suffice (they might all lie in the kernel of the same character). The arbitrary exponent 1/10000 is a safe constant for this sieve argument, not an asserted optimum.
