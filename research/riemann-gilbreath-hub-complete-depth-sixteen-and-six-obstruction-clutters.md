# Complete obstruction clutters at six and sixteen cap-291 hub returns

At each depth keep every individually permissive new prime, and allow each its own coherent start phase. A finite guard bank is inconsistent exactly when it contains one of the following cores:

**Six returns:** {199,223}, {139,193,199}.

**Sixteen returns:** {571,677}, {347,431,463,547,599,619,677}, **{347,431,463,547,599,647,677,691}**.

The eight-prime core at sixteen is new. The [previous hidden-core result](https://github.com/eliottcassidy2000/math/blob/edffb48c402c12f4c05408cb007affbf63bc1b3e/research/hardy-gilbreath-hub-complete-depth17-and-two-hidden-cores.md) found the six-return triple and the seven-prime core at sixteen, but did not claim completeness there. This closes both depths.

## Certificate by maximal avoiding banks

For each depth, compute the minimal sets of primes meeting each listed core; these are exactly the omissions shown below. A bank avoiding all cores is contained in a maximal avoiding bank, so it suffices to supply one tuple for each of those banks. The first numbers in each line are omitted primes and the second are the surviving word IDs (zero-based in the [five-block order](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md)). Larger primes are automatic by the endpoint count.

```
6 returns (137 individually permissible primes through 180m+1)
omit 199: 26,36,33,18,27,20
omit 139,223: 32,0,24,6,72,20
omit 193,223: 0,0,0,90,3,7

16 returns (328 individually permissible primes through 180m+1)
omit 347,571: 24,36,6,19,74,69,18,101,78,25,36,7,13,72,7,0
omit 431,571: 1,96,0,7,96,99,8,26,78,96,0,1,7,84,1,6
omit 463,571: 13,96,6,8,96,63,18,26,78,96,0,1,7,72,1,6
omit 547,571: 1,96,0,7,96,99,18,26,78,96,0,1,7,84,1,6
omit 571,599: 1,96,6,80,96,63,18,26,78,96,0,12,7,0,1,78
omit 571,619,647: 25,96,2,6,96,101,18,25,72,72,0,1,7,84,2,6
omit 571,619,691: 25,96,0,7,96,101,18,26,78,96,0,1,7,84,2,6
omit 677: 1,72,6,19,77,99,18,62,6,97,0,1,19,72,1,0
```

At sixteen there is a useful common-center description. Keeping no 677 always works. If retaining 677, one must omit 571 and either one of the five shared primes {347,431,463,547,599}, or omit 619 together with one of 647,691. Those are precisely the eight minimal omission patterns above, including {677}. At six the corresponding patterns are {199}, {139,223}, {193,223}. The certificate excludes all additional inclusion-minimal obstructions, regardless of size.

## Independent replay of the certificates

For each witness, form the union of its raw offsets O[w_j]+60060j and check that its endpoint offsets miss at least one class mod every retained individually permissive prime. The permissive bank itself can be formed with the [depth-30 phase boxes](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md). For each listed core, intersect the prime boxes recursively; each return slot stores the full 108-bit mask of accepted word IDs, not the folded digit mask. Discard a branch whenever any slot intersection is zero. I checked that the tree exhausts for each listed core, and checked every witness against raw offsets for its whole retained prime bank. These checks use different representations.

For discovery, start with the full bank, greedily shrink any inconsistent subset to a core, and recursively branch on omitting one of that core's primes. A found compatible bank certifies all its sub-banks. Duplicate omitted sets may be memoized. The compact proof of completeness is the small transversal table, not a claim that a greedy shrink alone enumerates all cores. This is wheel compatibility, not actual consecutive-prime realization or a Gilbreath proof.
