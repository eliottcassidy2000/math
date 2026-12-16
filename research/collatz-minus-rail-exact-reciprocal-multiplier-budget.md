# Exact reciprocal-multiplier budget on the signed minus rail

The [bijective signed table chart](https://github.com/eliottcassidy2000/math/blob/f2445d50c8b2b1bd941048a47b325ad17657e4e7/research/collatz-signed-odd-table-gluing-and-sharp-first-crossing-carry.md) puts the ordinary 3n−1 map on the negative side; combine odd updates with the first halving to get the shortcut in positive magnitudes. For **every** positive starting magnitude n on that rail, let n_j be its shortcut orbit, o_j its odd count, X_j=o_j−j log(2)/log(3), and r_j=2^j/3^o_j=3^(−X_j). Then the exact global identity is
```
sum_(j>=0) r_j = 4(n−L)−1 <= 4n−1 ,
L = limit_(j→∞) r_j n_j >= 0.
```
In particular X_j tends to infinity, and for every fixed A the prefixes with X_j <= log_3(j)+A have density zero. No periodicity, coefficient-survival, or bounded-height hypothesis is used. This is an assertion about the multiplicative clock on the minus rail, **not** convergence of its integer orbit.

## Proof

At an even step r_(j+1)=2r_j and r_(j+1)n_(j+1)=r_j n_j. At an odd step r_(j+1)=(2/3)r_j and r_(j+1)n_(j+1)=r_j n_j−r_j/3. The normalized magnitude is positive and nonincreasing, so L exists and summing over all odd steps gives
```
sum_odd r_j = 3(n−L).
```
Odd steps occur infinitely often (a positive integer cannot be halved forever). The reciprocal multiplier increases along any intervening string of even steps, and its largest value before the next odd step is that odd step's marked value. Since these latter values are summable, r_j tends to zero over all times. Finally sum the changes in r_j itself: an even step adds r_j and an odd step subtracts r_j/3. Telescoping yields sum_even r_j=(1/3)sum_odd r_j−1, proving the identity.

For the density consequence, any selected index j<=J with X_j<=log_3(j)+A contributes r_j>=3^(−A)/J to the sum. Apply this to the tail beyond an arbitrary fixed index, whose total tends to zero, and then remove the finitely many earlier indices. In particular a putative upper bound X_j<=log_3(j)+A for all large j would violate harmonic divergence. This strengthens the bounded-strip minus-side statement in [the mechanical-address obstruction](https://github.com/eliottcassidy2000/math/blob/1a33a91a01e8c8849ea703980ba9b4fc9bec0198/research/collatz-mechanical-address-not-positive-and-surplus-floor.md). On the +1 rail the same normalized mass instead **gains** r_j/3 at odd steps; the telescoping identity supplies no finite budget there.

The transfer is to keep [the actual odd clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-collatz-odd-conjugacy-midpoint-and-tower.md), charge [a marked common endpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/collatz-common-endpoint-gates-and-rule90-overlaps.md), and [distinguish a lost phase from an uncancelled signed carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-adjacent-swaps-overlapping-rule90-mersenne-selector.md). The precise sign in the transport, not the scalar doubling clock by itself, pays the budget.
