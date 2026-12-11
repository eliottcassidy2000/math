# Two erased dyadic digits: the Mersenne pair of offsets 1 and 3

For M=2^b>=8 let D_4(M)=gcd{binomial(M,k): 0<k<M, 4|k}. The tame Gaussian seam at f=2^j then reads the odd part of D_4(M) when only depths divisible by 4f are offered (the limit K=r/2 already suffices by symmetry).

**Exact gcd.** D_4(M) is twice the squarefree product of the following odd primes:
- p=M-1, if prime;
- p for which the base-p digit packet of M contains exactly four tokens, and every token p^i is 1 modulo 4.

A token packet has m_i copies of p^i, with m_i the digits of M. In the second bullet the all-minus case cannot arise since p does not divide M, so a units token is present.

**Cutoff test.** Given any odd p, compute the smallest of three candidates: one smallest token of each sign added together, or the four smallest tokens of one sign added together (two sign choices). Impossible candidates are omitted. Some proper lower index 4|k with unit binomial exists within cutoff T just when this minimum exists, is below M, and is at most T. Every subset of tokens that sums to 0 modulo 4 contains either an opposite-sign pair or four same-sign tokens. This proves the cutoff rule directly by Lucas, with no search over all depths.

For all depths, if both signs occur then the whole packet is minimal zero-sum only when it has two tokens. These must be 1 and p^h, since M is prime to p. The previous Mersenne argument gives h=1. If only one sign occurs, the minimal packet has exactly four tokens, giving the second bullet. At 2 the minimum valuation is one, via k=M/2. At each surviving odd p it is also exactly one: for p=M-1 use k=4. In the all-plus four-token case let i be the highest occupied digit. If p>=5, k=4p^{i-1} is proper and borrowing for the digit at i-1 takes exactly one step, because there is a token at i and fewer than four at i-1. At p=3, i is even and at least two, and k=3^{i-1}+1 is a proper multiple of four with exactly one borrow (the units token already exists and i-1 is initially empty). This proves the exponents.

**The large-prime alphabet is exactly two offsets.** For p>sqrt(M), the four-token case has only digits at 0 and 1, so M=jp+(4-j) for j=1,2,3 and p=1 mod 4. The j=1 case is p=M-3. The j=2 case forces p=2^{b-1}-1=3 mod 4, impossible here. The j=3 case requires even b and p=(2^b-1)/3; factoring (2^{b/2}-1)(2^{b/2}+1) leaves p prime only at b=4, yielding p=5. Therefore for b>=5 the prime factors of D_4(M) above sqrt(M) are exactly the primes among M-1 and M-3. For instance D_4(64)=122, so the corresponding Gaussian obstruction retains 61 even though 63 has no new prime.

## Any number of erased dyadic digits

Replace 4 by 2^h. A prime survives all proper lower indices 2^h|k exactly when the whole packet, reduced modulo 2^h, has no proper nonempty zero-sum subsequence. In this situation the total is zero assuming h<=b, and a minimal sequence has length at most 2^h: the running sums before the final step are all distinct, since equal running sums would give a proper zero-sum segment. This gives a fixed-digit-sum arithmetic necessary condition for every deeper bank, without assuming any prime-pattern conjecture. To calculate the exact cutoff, process tokens in increasing order and track the minimum nonempty sum for each residue, starting a singleton on each new token or adding it to an existing subset. The minimum in residue zero is the first legal lower index, unless it consumes the whole packet.
