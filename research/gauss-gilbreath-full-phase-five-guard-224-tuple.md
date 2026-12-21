# Five guards are sharp for all twenty cap-six phase tapes

The [full phase](https://github.com/eliottcassidy2000/math/blob/df613ffc25d47f7320f801fc9351b7a1a14112f8/research/gauss-gilbreath-cap-six-full-phase-torsion-and-prime-scan.md) has sixteen ten-gap tapes in a 4×4 array and four eleven-gap tapes in a 2×2 array. They admit a **single 224-form admissible family**, additive on each array, using exactly the five guard primes 13,17,19,23,29 beyond the original wheel. Both guard count five and largest guard 29 are sharp even allowing independent corner phases, in the model with a common affine parameter and fixed base wheel.

This extends the named [nine-corner 99-form lift](https://github.com/eliottcassidy2000/math/blob/f93766a878982b3de7ef72c0b3a600a8571c3e87/research/littlewood-gilbreath-crown-admissible-99-tuple-shore-guards.md). The family is admissible, not known to take simultaneous prime values. Under Dickson, all twenty exact consecutive-prime tapes occur together at additive roots, with the named integral Z/3 still present in the full accepted ten-gap phase.

## Two additive arrays on the same modulus

Order the four short prefixes (3263,3245,3623,5423) and suffixes (453436,615436,633436,435436). The phase at a guard prime is minus the offset it strikes. Let 13 and 19 depend on the prefix row, with holes
```
12 18
22 12
12 10
 6 12
```
and let 17,23,29 depend on the suffix column, with holes
```
42 76 40
36 76 46
36 76 42
46 76 40
```
The two prefix holes and three suffix holes are exactly the five omitted offsets of each cell. None of these residues strikes any retained offset in its cell.

For the four long tapes, use prefix rows (3335,3353) and their companions obtained by replacing the first two gaps 33→51 as a column switch, then append 4264351. Prime 13 strikes 22 or 18 by row, prime 19 strikes 10 or 6 by column. The shared holes 42 and 46 are struck by 23 and 29. At 17 put every long root in residue 1, safe on all four tapes. This makes both arrays additive at every guard.

For all other primes up to 224 keep 271 mod p if p divides 2310; otherwise p>29 and the union of retained offsets has at most sixteen members, so choose a common safe residue for both arrays. Use CRT to obtain a common modulus, the product of primes at most 224. Lift additive row and column differences by multiples of this modulus to make all twenty span-78 intervals disjoint. Beyond 224 the common slope is invertible and the 224 retained forms can exclude at most 224 residue classes. At the screened primes every retained form is nonzero modulo p. At each skipped site either an original wheel prime or a named guard divides the form, making it composite for sufficiently large positive parameter. This proves admissibility and all adjacency guards independently of Dickson.

## Sharpness

At the short tape 3245435436 the five omitted offsets are 12,22,40,46,76. The only allowed guard that can strike two of them without striking a retained point is 17, acting on (12,46). To check, a double strike requires p to divide an even difference of two holes, so only 13 through 37 need checking against the retained offsets. No triple is possible. Any cover by four guard primes therefore must include 17.

At the long tape 33534264351 the holes are 10,18,42,46; every one shares its residue mod 17 with a retained offset (respectively 78,52,76,12). Moreover no prime p>11 can strike two holes safely. Their six pairwise differences are 4,8,24,28,32,36, all with prime factors at most seven. This tape needs four useful primes other than 17, impossible with a four-prime common set. Since there are just four primes between 11 and 29, the sharp guard ceiling follows as well.

The two families give a finite parity and CRT closure; no corresponding infinite Gilbreath wall bound is claimed.
