# The full omission density limit set is an arithmetic unit-fraction ladder

Combining the [all-sequence limit argument](https://github.com/eliottcassidy2000/math/blob/f375d2bdf48e793e9ba33e249aa93bfaa7df0dd6/research/erdos-omission-all-shore-density-limit-values.md) with the [six-value detuning table](https://github.com/eliottcassidy2000/math/blob/014d8ec982dc8c94af1dd5a0542275757fc10aac/research/hadamard-erdos-spread-rational-detuning-six-resonances.md), the set is exactly

    {1/4, 1/2}
    union {1/2 + 1/(6n) : n>=1}
    union {1/2 - 1/(6n) : n>=2}.

Indeed every unequal-rational positive correction is of the form 1/(6pq), and every negative correction has denominator 6 times an integer: pq, 2pq, 2q(p+q), or 2p(p+q). Here pq>=2. Conversely the slope 1:n for n>=2 realizes both signs at denominator 6n, via the exact ray and either positive detuning. The square case supplies 1/4 and the positive n=1 value 2/3; its 11/24 already lies on the negative ladder at n=4. The generic case supplies 1/2. In particular the missing negative rung n=1 would be 1/3, which no growing shores realize as a limit.

The positive ladder also reads an arithmetic multiplicity. Fix n>=2 and identify each aspect ratio with its reciprocal. The number of slopes supporting 1/2+1/(6n) is exactly 2^(omega(n)-1), where omega(n) counts distinct prime factors. A contributing reduced ratio is precisely a coprime factorization pq=n. Each full prime power dividing n must go to exactly one of p,q, and swapping the shores divides the count by two. The same multiplicity holds for the negative rung when n is odd, because the three other families of negative denominators are even multiples of 6. In particular on an odd prime rung the single slope is 1:n; prime powers also have this uniqueness. This interprets the arithmetic of the family inside the stipulated host, not as a claim about either unrestricted Erdős problem.
