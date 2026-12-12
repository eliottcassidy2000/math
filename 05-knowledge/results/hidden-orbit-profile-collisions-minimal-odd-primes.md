# The first unmarked hidden-profile collision at every odd prime

For a prime p, compare p-power cycle inventories of the same total port size using just the **abstract additive groups of every positive power of the unscaled cyclotomic hidden ideal at every rational precision p^k**, without multiplication or labeled maps between these groups. The sharp minimum size of a collision for every odd p is
```
                         3(p−1).
```
Already at p=3, six ports suffice: three fixed ports plus one 3-cycle, versus two 3-cycles. This is below the ternary 26-port example of the [equal-middle three-level family](https://github.com/eliottcassidy2000/abstract-structures/commit/7522c729c3712f9c56a0eca4ae3f508bdb18f477), which imposes that both positive depths occur and that their middle multiplicities agree. Our minimum is among p-power inventories; it is not a minimum among arbitrary mixed tame orders.

## Exact collisions on the two levels 0 and 1

Write x,y for the counts of fixed points and p-cycles, and N=x+py. By the [hidden block formula](https://github.com/eliottcassidy2000/math/blob/2f558a21b9534c69772b239ab3033d97995bf6be/05-knowledge/results/cyclotomic-hidden-transfer-spectral-digit-filtration.md), every target p-cycle accepts exactly one hidden digit from each source orbit, at **every** precision p^k. Each digit is killed by p; all hidden products of two factors vanish. Blocks into fixed targets contribute nothing. Thus even keeping multiplication inside K does not distinguish these shallow collisions: it is the zero multiplication on the same additive group. The reductions from precision p^(k+1) to p^k are zero on K, since the hidden digit at precision p^(k+1) is divisible by p^k. Therefore the full nontrivial profile is the elementary abelian group of rank
```
             y(x+y) = y [N−(p−1)y].
```
At the same N, different y and z give the same profile exactly when N=(p−1)(y+z). Neither can be zero in a genuine collision, since every positive y has nonzero rank. Thus y+z≥3. Taking y=1 and z=2 attains the lower bound when p≥3: the corresponding fixed-point counts are 2p−3 and p−3. In both cases the hidden rank is 2(p−1). As p²>3(p−1), no inventory with a cycle of length p² or more fits below the proposed first size. Hence the two-level minimum is the unrestricted minimum for p-power inventories at odd primes. For p=2 the two-level condition would require y+z=N while each is at most N/2, so no distinct pair is possible.

## With both positive levels required, a smaller unequal-middle family

There is also a quadratic-size collision with all lengths 1,p,p² allowed and both positive levels present, rather than the cubic size forced by fixing y in the equal-middle family. For odd p take
```
N = (p−1)(9p−1)/2,
(x,y,z)  = ((6p²−9p+1)/2, (p−1)/2, 1),
(x',y',z') = ((3p²−6p+1)/2, p−2, 2).
```
Both have size N and are nonnegative. With M=x+y+z, the two scalars for depths 0,1,2 are C=zM and D=(y+z)(M+(p−1)z), as in the equal-middle calculation. Substitution gives in both cases
```
C=(p−1)(3p−1),      D=3p(p²−1)/2.
```
At p=3 this recovers the 26-port pair; at p=5 it gives the unequal-middle 88-port pair (53,2,1),(23,3,2). This proves an O(p²) upper bound in the stricter two-positive-depth class, without claiming its sharp minimum for general p.

A single fixed test port detects the two-level minimum immediately: the added hidden dimension modulo p is the number of p-cycles, respectively one or two. The coincidence concerns isolated additive groups, not a conjugacy of the integral data.
