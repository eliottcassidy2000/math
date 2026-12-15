# The real prime right edge: interval census and a Rule 90 lower bound

For a prefix ending at p_n (p_0=2), write r_i for the rightmost entry of its depth-i absolute-difference row. Thus r_0=p_n, r_n is the apex, and r_1 through r_(n-1) are even. For an incoming even gap g the fold starts at g and applies x -> |r_i-x| for i=1,...,n. When the old apex is 1, the inputs to the final fold that give a new apex 1 are 0 and 2.

Pull back that set, reading r_(n-1) down to r_1. The preimage of the full even interval [0,B] under x -> |r-x| is the full even interval [0,B+r] if r<=B; otherwise it is exactly the translated interval [r-B,r+B], missing zero. The complete-interval certificate starts at B=2, requires r<=B, and adds r at each step. A passed certificate gives exactly all even inputs in [0,2+sum_i r_i], not merely a safe subset. This test alone is not a preservation proof.

## Consecutive primes and a one-omission control

Among 29,977 primes through 349,981 there are 29,976 noninitial prefixes (ending at 3 or later). Every one passes the complete-interval test. At all 29,975 of these with a following prime inside the census, the actual gap belongs to that interval. For example, among prefixes of lengths 16,385–29,976, the minimum radius is 16,144 (at 180,731), and the smallest ratio of radius to actual next gap is over 216.

Test a different question: for each genuine prefix ending at a prime in [3,10000], append every even gap up to min(B,300), including synthetic continuations. There are 164,841 cases. Exactly one breaks the complete-interval certificate for the *next* step: 29 with gap 8, giving 37 and skipping 31. The old and new right edges, starting with their endpoints, are
```
29,6,2,0,0,0,0,0,2,1
37,8,2,0,0,0,0,0,0,2,1
```
The appended prefix itself still has apex 1. Its exact basin for a further gap is {2,4,6,8,10,12,14}. The only hole below the new maximum is zero, so this does not obstruct a positive next gap. In particular the implication “current complete interval plus admissible input preserves completeness” fails even with a genuine prime prefix and prime-valued extension. The [two-omission census](https://github.com/eliottcassidy2000/math/blob/8415f2cc1e41d28c958f9720bb4cdde2fb071960/research/gilbreath-two-prime-omissions-actual-suffix-census.md) checks the complementary question of whether an apex actually fails after omissions.

## Exact parity lower bound, conditional only on having a complete interval

For j>=1 put q_j=(p_j-1)/2. For i<=n-1 the parity of r_i/2 is
```
bit_i = sum_{j=0}^i binom(i,j) q_(n-j) mod 2.
```
Indeed the original length-(i+1) window consists entirely of odd primes, so subtracting 1 and dividing by 2 converts its absolute differences to those of q, and absolute difference reduces to addition mod 2. This is the backward Pascal transform, with diagonal 1. Consequently
```
B >= 2+2 * number of nonzero bit_i (1 <= i <= n-1)
```
on a complete edge. The first L such bits vanish exactly when the last L+1 primes all have the same residue mod 4: triangular inversion reduces the transformed word (q_n mod 2,0,...,0) to a constant word by the binomial theorem. More generally exactly 2 sum_(j=0)^k binom(L,j) of the 2^(L+1) residue-sign words give at most k nonzero bits in the first L positions. This count needs no probabilistic assumption. To turn it into an actual-prime lower bound requires exclusion of the exceptional transformed words uniformly over consecutive prime blocks, not just absence of a long run of one original sign. The radius bound does not by itself prove the complete-interval step, a Cramér-scale gap cap, or Gilbreath.

## Replay

Maintain one array e. Appending p starts x=p; for each old index save a=e[i], assign e[i]=x, then set x=|a-x|; append that final x. This gives the rows above directly and uses O(n) memory for n primes. At each prefix independently scan e from index n-1 down to 1, starting at B=2; stop if e[i]>B, otherwise add it. For the 10,000 control copy e, apply one further append for each even gap in range, and rescan. Direct set preimages at the exceptional prefix give the seven allowed gaps listed above.
