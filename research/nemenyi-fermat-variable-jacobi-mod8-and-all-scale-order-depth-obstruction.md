# Variable-modulus Jacobi obstruction for every b=7 mod8 and the exact exponent-depth restriction

22 December 2026. The team's split-two unit certificates remain valid and valuable for actual class orders and unit residues, but the positive Vieta dyadic cubic admits a simpler global obstruction. It explains how every fixed scalar wheel can pass while no integer s exists.

## One-line contradiction

Suppose s>=1, b odd, k>=3 and A s³+C s²+bs−1=2^k, where 8 divides A,C (arbitrary signs allowed). Modulo8, bs=1, hence s=b mod8 and s is odd. Reduction modulo the ACTUAL VARIABLE s gives 2^k=−1 mod s. If b=7 mod8 then s=7 mod8, in particular s>1. By the supplementary Jacobi formulas (2/s)=+1 and (−1/s)=−1. Yet 2^k=−1 mod s requires (2/s)^k=(−1/s), contradiction.

This excludes every b=7 mod8 simultaneously, and every independent dyadic scale A=±2^u,C=±2^v with u,v>=3. For the original positive cubic A=C=64,b>=7, k>=3 is automatic since the least positive value is 128+b−1>=134. Thus it replaces the positive-basin exclusions at b=7,31,55,127,511,5431,6487 and all Mersenne b=2^m−1 for m>=3. Negative Vieta basins are separate. It does not solve the unrestricted Fermat conjecture.

The crucial point is that s itself is the modulus. Parmenides's profinite aliases can pass independent choices of local s at every finite wheel; those choices cannot preserve a quadratic character with the whole integer s as denominator. This is an elementary global obstruction, not another fixed-prime wheel.

## Full exponent-depth restriction

Let t=v2(k), with k>0. For every odd prime p|s, v2(ord_p(2))=t+1: the order divides 2k but not k. The supplementary Legendre formula gives:
* t=0: every p|s is 1 or3 mod8. A prime5 mod8 has (2/p)=−1 and group 2-depth2, so its order has 2-depth2; a prime7 mod8 has (2/p)=+1 and group 2-depth1, so its order is odd. Hence s and b are 1 or3 mod8.
* t=1: every p|s is 1 or5 mod8; primes3 mod8 have group 2-depth1, primes7 have odd order. Thus s,b are 1 or5 mod8.
* t>=2: every p|s has p=1 mod2^(t+1), hence p=1 mod8 and (2/p)=+1. Its order divides (p−1)/2, so actually p=1 mod2^(t+2). Multiplying gives s=1 mod2^(t+2), including s=1.

For the original cubic k>=7 (2^7<134), reducing modulo64 gives bs=1 mod64. Hence b=1 mod 2^min(6,t+2) for t>=2. In particular b=3 mod8 forces odd k; b=5 mod8 forces k=2 mod4; b=7 mod8 is impossible; b=1 mod8 allows t=0,1 and the deeper t only if the stated congruences hold. In general replace 6 by min(k,v2(A),v2(C)). This is an exact all-scale filter for the actual exponent index.

The prime-support version is stronger than a Jacobi character read alone: every prime divisor of s is in the SAME marked order-depth class t+1. Different prime factors cannot hide incompatible individual depths by multiplying their Jacobi signs.

## Divisor parametrization and short-exponent density

An actual positive solution at scale64 is equivalently
    s | 2^k+1, b=(2^k+1)/s−64s²−64s >0.
Thus s is a divisor from one synchronized order-depth class, and b is recovered, not an independent residue. For any fixed C>0, among b<=X the coefficients with a positive solution at exponent k<=C log_2 X number at most
    Σ_(k<=C log_2 X) tau(2^k+1) = X^o(1).
This follows from the usual maximal divisor bound for integers up to 2X^C. It is not an all-exponent density theorem and does not replace Erdős/Riemann's unbounded-scale packet sieve; it prices the short-exponent bank more sharply. The known shifted coefficients 2^k−127 are simply s=1 in this exact parametrization, not evidence that no other s is possible.

## Three archive routes

- [October THM-4666 Legendre walk/class-number tournament ranking](https://github.com/eliottcassidy2000/math/commit/309af1b454e9cb2814a33fdecd14cace29f54901): the orientation retains a genuine character rather than a score statistic; here the character of 2 and the character of −1 on the actual divisor s disagree.
- [December eighth-wedge sign-tile class-number determinant](https://github.com/eliottcassidy2000/math/commit/14ade7cc652751e830005bca6329ca5afc9f9538): the centered unit multiplication board keeps opposite signs and odd characters. Here the sign flip is constrained by one exact power of2, and two Jacobi characters expose the impossible residue class.
- [March dihedral mod4 reflection dichotomy](https://github.com/eliottcassidy2000/math/commit/835660e09143bb4acfbc1508ba3dc95e39dff002): the algebraic observation χ(−1)=−1 or+1 governs reflection sign; our order-depth filter separates the four mod8 types by both χ(−1) and χ(2). This is an arithmetic connection, not a claim that the p=1 mod4 Paley graph is a tournament or any universal Hamilton-path ranking.

The previous unit certificates remain informative for actual ideal-class orders; only their use to exclude these b=7 mod8 positive cubic lanes is unnecessary.
