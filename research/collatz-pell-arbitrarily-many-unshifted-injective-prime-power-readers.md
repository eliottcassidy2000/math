# Higher dyadic layers give arbitrarily many injective raw Pell readers

The [two disjoint cyclotomic banks](https://github.com/eliottcassidy2000/math/blob/0288506fa64f4150f20972fe9ba019acf78fcb3c/research/collatz-pell-two-disjoint-universal-raw-relay-banks.md) handle the order-q and order-2q layers. Combining higher layers with the [short-relation divisor bound](https://github.com/eliottcassidy2000/math/blob/a9144a0418fa2a6fd803ddff42bbdb421f929ba5/research/collatz-pell-short-relations-subexponential-common-fold-bound.md) gives a stronger unconditional statement:

**For any odd target prime q whose phase is free, and any finite number of readers, one can choose that many distinct primes, one finite power at each, so that each unshifted B read individually determines the q phase.** The readers share one fixed dyadic phase and one actual square-join seed. No sign bit and no shifted measurement is needed. This does not say each prime works to the first power.

## A high order layer

Write U=5+2√6, V=7+2√6, let g=2^(n−1), N=gq, W=U^g, and m=(q−1)/2. Use the positive integer
```
S_n = W^(-m) (W^q+1)/(W+1).
```
It is integral because the numerator quotient is an alternating reciprocal polynomial of degree q−1. Its evaluation is fixed by quadratic conjugation. Also S_n = W^m(1+W^(-q))/(1+W^(-1)) > U^(g m)/2.

Take n sufficiently large. For an odd prime p|S_n with p≠q, W cannot be −1 mod p: substituting −1 into the alternating polynomial gives q. Reduction is in the split or nonsplit quadratic algebra, and W^q=−1 forces W to have order 2q, since the only other possible order is 2. Therefore U has exact order 2^n q. The exceptional prime q cannot divide S_n once 2^n>q+1: in characteristic q vanishing would force W=−1 and U would have order 2^n in the group of order q±1. The prime 2 does not divide the alternating sum, since W≡1 mod 2 and q is odd. Any fixed finite set of bad primes for the raw seed map is excluded by taking n larger than their possible unit orders (3 can also be checked directly, where W=1 for n≥2). Thus the prime supports of the successive sufficiently high layers are disjoint. Modulo the full factor p^v||S_n, U^N=−1, because W+1 is a unit there.

Fix e≡a (mod 2^n), and let e=a+2^n j with j mod q. The signed q-orbit at this prime power has order q. If raw square reads for different j coincide, the points differ by signed conjugation, with (V U^{2a+2^n c}=±5), where c is the sum of the two j coordinates mod q. This follows by taking signs on X and Y separately; neither coordinate can be zero mod p in a collision since the odd-order orbit cannot contain an overall sign change. Thus a folded reader has at most one center c.

## A whole layer cannot be folded

Partition the full prime powers of S_n that fold by their centers c. For a fixed center set b=2a+2^n c. Find 1≤k≤K, |r|<N/K and r≡kb mod N by the pigeonhole principle. The identity U^N=−1 can affect only an overall sign, so every prime power in this group divides the √6 coefficient of V^k U^r. The coefficient is nonzero by the nonintegral trace of V/5. Its absolute value is below H=V^K U^(N/K)/(2√6). There are at most q center groups. If *every* full prime power folded we would have S_n < H^q.

For fixed q and sufficiently large n this is impossible: with K=ceil(√N), log H=O(√N), while log S_n grows linearly in N. For a concrete sufficient size bound, g≥100q gives √N≥10q, so q log H≤(log V+log U)N/10+q log V; this is already below (N/3)log U−log 2 < log S_n. Still take n large enough to exclude bad primes. Hence each sufficiently high layer has a **single unfolded prime-power reader**, uniformly for any fixed a (the reader can depend on a). The proof also works with truncated prime powers if their product exceeds H^q.

## Common seed and fault consequence

For finitely many layers choose the dyadic phase at the largest layer compatible with the chosen rung; reduce it for the others. This fixes only a power of two and leaves the free q phase available via CRT. Earlier admissible marks can be retained when they themselves leave that q phase free. Large exponent representatives preserve the two actual first meetings. One reader per layer gives pairwise distinct primes. For any t wrong reports and s flagged erasures, **2t+s+1 unshifted reports suffice** by decoding each residue independently and majority voting. This is also the basic query lower bound for arbitrary errors and erasures over a nontrivial target, even without restrictions on the alphabet: if two candidates differ, a shorter transcript can split the disagreements between their error budgets and erase up to s of them. The result concerns these finite relay reads, not an infinite simultaneous assignment or a Collatz descent theorem.
