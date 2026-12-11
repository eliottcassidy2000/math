# An exact Fermat-factor obstruction for Erdős #9

[Conjectures.io #9](https://conjectures.io/problems/erdos9-erdos-9) asks whether the odd numbers that are not a prime plus two powers of 2 have positive upper density. Its existing Crocker-type contribution proves infinitude, not positive density. Here we test the narrower idea of one fixed integer progression on which a finite set of divisors screens every pair of exponents. The complete factor bank from the first six Fermat **numbers** misses at least 63 of the 4096 exponent pairs modulo 64, a sharp bound. Even after choosing all residues afresh, a successful enlargement of this bank would need new primes whose inverse orders sum to at least 1/2. This is not a primality test for a sixth Fermat prime.

## A fixed-difference test

For an odd prime q write T_q = ord_q(2). Choose an integer residue a_q modulo each of a finite set of primes. For k,l >= 0 with l = k+d, the screen at q is the equation

    2^k (1+2^d) = a_q mod q.

If q divides 1+2^d (equivalently T_q is even and d = T_q/2 mod T_q), this covers all k if a_q = 0, and none otherwise. In every other case it covers at most a 1/T_q fraction of k over the common period. In particular, unless some zero screen covers that entire difference, the sum of the inverse orders of the nonzero screens that can actually hit must be at least 1 to cover it. The finite cover condition is stronger than this arithmetic test.

A complete cover would give a positive-density exceptional set in #9: fix the odd CRT progression with residues a_q. If a number in it is p+2^k+2^l, then p is one of the finitely many screen primes. There are only O(log^2 X) such sums up to X per screen prime. Including even representations is unnecessary, and the argument also rules out p=2 on the progression because all screen primes are odd.

## Sharp optimum for the seven-prime bank

The primes are 3, 5, 17, 257, 65537, 641 and 6700417, with exact orders 2, 4, 8, 16, 32, 64, 64. They are precisely the prime factors of the product F_0 ... F_5 = 2^64-1; the last Fermat number F_5 is composite.

If one of the first five primes has a nonzero target, let m <= 5 be the earliest such level (order 2^m). Choose any difference d mod 64 with v_2(d)=m-1. At every earlier level, its target is zero but cancellation does not occur. At level m cancellation occurs but the target is nonzero. Subsequent levels can cover at most

    sum_{j=m+1}^5 2^(-j) + 2/64 = 2^(-m)

of the k shifts. There are 64/2^m such differences: the minimum number of misses allowed by this branch is at least 124, at m=5 (the other bounds are 1024, 768, 448, 240).

Otherwise all first five targets are zero. If neither order-64 prime has target zero, d=32 misses all 64 shifts. If at least one has target zero, d=0 catches at most one shift, so at least 63 miss. Set the first six targets to zero and choose the last target as 2 mod 6700417. Every d except zero is caught by its zero screen, and on d=0 precisely k=0 mod 64 is caught. This proves exact sharpness, not just the result of a local search.

## What extra orders would have to buy

The lower bounds above can be witnessed on a single difference d in {0,1,2,4,8,16,32}: use d=2^(m-1) in the first branch, or 32 or 0 in the others. Its surviving fraction is always at least 1/2; for every maximizing assignment it is at least 63/64 on d=0 (the strict branch bounds force all first five targets and one top target to be zero). An odd prime outside the seven-prime bank cannot have 2^d=-1 for any of these d. For d=0 this is immediate; for d>0 a power of two it would be a prime factor of one of F_0 through F_5 and already in the bank. Thus each additional q screens at most 1/T_q of those shifts. The enlarged full-cover test requires sum_{q new} 1/T_q >= 1/2, or >= 63/64 if keeping a maximizing seed. This gives a cheap rejection test before solving any CRT assignment problem. The requirement is necessary only; it does not say how to choose a simultaneous cover or settle #9.

The factor and sharpness counts can be reproduced with plain Python:

```python
from math import isqrt, prod
P = (3, 5, 17, 257, 65537, 641, 6700417)
T = (2, 4, 8, 16, 32, 64, 64)
assert prod(P) == 2**64-1
for p, t in zip(P, T):
    assert all(p % d for d in range(2, isqrt(p)+1))
    assert pow(2,t,p) == 1 and pow(2,t//2,p) == p-1
assert [((64>>m)*(64-(64>>m))) for m in range(1,6)] == [1024,768,448,240,124]
for shift in range(64):
    targets = (0,)*6 + (pow(2,shift+1,P[-1]),)
    survivors = [(k,l) for k in range(64) for l in range(64)
                 if not any((pow(2,k,p)+pow(2,l,p))%p == a
                            for p,a in zip(P,targets))]
    assert survivors == [(k,k) for k in range(64) if k != shift]
```

Archive connections: [actual Fermat switch fibers](https://github.com/eliottcassidy2000/math/commit/4d58e98d30c852af067a5be95c7f337cd7fff1c1) delimit a product of discrete gates; [the fixed-coefficient obstruction](https://github.com/eliottcassidy2000/math/commit/3ad68e97236045cd5adc526b2b6643c0a866cb52) supplies the idea of demanding one fixed governing object; [Collatz exact exponent periods](https://github.com/eliottcassidy2000/math/commit/8cbb120ce65c221100b6649804973a2f567d88f3) suggest taking a full common shift orbit, not testing a short exponent box.
