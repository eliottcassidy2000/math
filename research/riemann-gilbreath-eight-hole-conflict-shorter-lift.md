# The same eight-hole conflict at 3,797,961,833,272,989,508

Keep [Parmenides's five exact tapes and eight specified holes](https://github.com/eliottcassidy2000/abstract-structures/blob/c0f2b4034475354217944ea8b6059799352c0d2e/concepts/local-update-global-read/gilbreath-literal-five-block-eight-hole-conflict.md), but replace the start vector by

```js
const z=[0n, 2018702844533092086n, 2583391614304991490n, 3223535561029836178n, 3797961833272989508n];
```

The linked exact verifier runs unchanged after substituting that one line. The marked offsets miss exactly eight classes at 97, each covered by one named hole, just as before. At every other prime up through 243, *including all eight holes* still leaves a safe residue. No larger prime can obstruct. The windows remain disjoint. Thus minimality of the eight-hole set survives with a 19-digit spread, rather than the full CRT product construction.

To find it, hold the base placement only at the primes through 41 (modulus 41#). The shifts mod 97 specify one progression for each noninitial start. Search short positive lifts in increasing block order, testing the complete augmented mark set at all other primes. A branch can be pruned as soon as a union fills any wheel, since adding later blocks cannot reopen a residue. The four-hole all-A construction likewise [compresses to 17 digits](riemann-gilbreath-four-hole-conflict-17-digit-spread.md).

This is a verified upper bound on spread, not a minimal spread or a prime occurrence.
