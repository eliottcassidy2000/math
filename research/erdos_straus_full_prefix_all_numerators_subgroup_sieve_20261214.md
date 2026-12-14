# The fixed-prefix attainable-row count for every numerator

Fix m>=4. Let A_m(K) count the row indices Y<=K that occur as the first Type II row for infinitely many primes in the fixed +1 full-prefix class for that Y. Then

    A_m(K) ~ [m/phi(m) * sum_(1<=s<m, gcd(s,m)=1) 1/s] K/log K.

The [numerator-four count](https://github.com/eliottcassidy2000/math/blob/319d400bf4be8706c3430c9909439661bbc04080/research/erdos_straus_full_prefix_complete_m4_and_density_20261214.md) is its (8/3) special case. The new step is a finite subgroup diagnosis of *all* incompatible cofactors s, not just those where one residue class suffices. For fixed s>=3 and (s,m)=1 the incompatible primes q<=X with sq≡−1 (mod m) are

    O_(m,s)(X (1+log log X)^(I_s/2-1) / (log X)^(2-1/I_s)),

where I_s is the smallest index of a subgroup of (Z/sZ)^* that excludes -1. For s=1 or 2 all sufficiently large prime-letter rows are compatible. This counts row indices that can be forced, not the distribution of first rows over input primes or a proof of the unrestricted conjecture.

## A failed terminal has boundedly many prime factors outside a subgroup

For prime q>m and D=sq with 1<=s<m, q is fresh and the shared overlap is exactly s; for large q the cofactor s is in the prefix. Write Y=(sq+1)/m. By the [primitive-terminal test](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md), compatibility is exactly whether the unit group G modulo s reads -1 as an eligible ratio a/c. In additive group notation form the sumset S of {0,g,-g} over each prime factor of Y, counted with multiplicity, using its residue g. This is exact: if a prime appears v times, its net exponent can be anything from -v to v, and can be realized by giving that many copies to one side only. Thus it still respects gcd(a,c)=1 and ac|Y.

Suppose S omits the distinguished element h=-1. Its stabilizer H cannot contain h since 0 is in S. In G/H the final sumset has trivial stabilizer and omits the coset of h. Every prime class outside H strictly grew the projected sumset at its step: if adding {0,g,-g} has no effect, translation by g already stabilizes the current finite sumset and continues to do so after every subsequent addition. The projected set starts with size 1 and ends at size <=[G:H]-1. Hence Y has at most [G:H]-2 prime factors outside H, counting multiplicity. Conversely is not claimed; this is an exact certificate needed for the upper sieve.

The largest avoiding subgroup has fraction 1/I_s. To compute I_s, write the Sylow 2 subgroup of G as cyclic factors. If h has nonzero component on a factor of order 2^a, the component is its unique involution. Choose the smallest such a. Then I_s=2^a: projection to that factor works, while h belongs to 2^(a-1)G and hence dies in any quotient whose order is not divisible by 2^a. In CRT terms the exponent a is 1 if 4|s, and otherwise it is min over odd primes l|s of v_2(l-1). For instance s=3 gives the half-dimensional term, while s=5 gives denominator power 7/4 with one log-log factor.

For the subgroups of minimum index I_s, the quotient is in fact cyclic of order I_s: its image of h lies nontrivially in 2^(a-1)(G/H), so the exponent equals its order. Every intermediate signed sumset is symmetric, and never contains the unique nonzero self-inverse residue, the image of h. Hence each strict expansion adds at least two points. The number of prime factors outside H is therefore at most I_s/2-1. This group bound is sharp: repeat any generator I_s/2-1 times and its signed interval still omits the middle residue.

## Sieve with a bounded exceptional list

Fix H and k=[G:H]-2. Set z=X^eta for a sufficiently small constant eta depending on m,s, and ignore primes q<=z at a negligible cost. Omit primes dividing 2ms throughout. For a failed q, let d be the squarefree product of primes l<=z with class outside H that divide Y. There are at most k such l, so d<=z^k. Sum over all such d. For fixed d the conditions sq≡−1 modulo m and d give one class modulo md. In the progression parameter, each prime l<=z not dividing 2msd forbids the residue q=0; if l is outside H it also forbids the distinct residue sq+1=0. The interval has length O_m(X/d).

Use [Montgomery's arithmetic large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) at cutoff R=X^(1/4). The numerator of the bound is O_m(X/d+R²)=O_m(X/d) since eta k is small. The denominator is at least a constant times the Euler product over l<=z of 1+nu(l)/(l-nu(l)), where nu is the number of forbidden classes. To see this, expand the product over squarefree choices; with probabilities nu(l)/l independently selecting l, the expected log of their product is O(log z), by the elementary Chebyshev sum. Choosing eta small makes this <=(1/2)log R, so at least half the product weight lies on products <=R. Leaving out d removes at most k factors and costs a bounded constant. Mertens in fixed progressions now gives denominator order (log X)^(2-|H|/|G|). Sum over d using

    sum_(omega(d)<=k, d squarefree, primes(d)<=z) 1/d
      <= sum_(j=0)^k (sum_(l<=z) 1/l)^j/j!
      = O_k((1+log log X)^k).

There are finitely many H. For subgroups of minimum index use k=I_s/2-1. Larger-index subgroups have a strictly larger logarithmic denominator exponent, so their fixed log-log powers are absorbed. The stated bound follows. In particular it is o(X/log X). The small groups s=1 and s=2 have h=0 and the pair (1,1) already works.

## Count terminal row indices

For each unit s modulo m, prime-letter terminal rows through K come from q<=(mK−1)/s in one reduced class modulo m. The prime number theorem in progressions and the error bound above give (m/(s phi(m))+o(1))K/log K. Different s do not double count once q>m, since the prime q is then unique. By the [explicit fresh-power cutoff](https://github.com/eliottcassidy2000/math/blob/730ec753e93e27c28f7e54e2e2a6b14a3742f3f8/research/erdos_straus_no_fresh_even_powers_multiple_four_numerator_20261214.md) only prime letters and prime squares remain beyond finitely many terminal moduli; even counting every square contributes O_m(sqrt(K)). Sum the prime-letter asymptotics.
