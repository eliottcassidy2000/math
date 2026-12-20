# Cutting at each new wheel phase lowers cap eleven to 151

The [wheel-through-23 bound](https://github.com/eliottcassidy2000/math/commit/6669216d75adff7c9e0b2df593c8240b91f3f3ae) gives cap-eleven maxima \((178,23,13)\). Adding 29 gives exact wheel maxima
\[
 (151,23,13).
\]
These are unconditional all-height upper bounds for the three lanes on actual consecutive primes. The endpoint achieving 151 has only been certified on the nine-prime wheel.

## Branch and cut

Begin with the base wheel of modulus \(3\cdot5\cdot7\cdot11\cdot13\cdot17=255255\), cut at every forbidden gap \(>11\). There are 22 full segments per period; one can construct them in a doubled period, deduplicating by the starting offset. At every refinement by \(p=19,23,29\), try each omitted class of that prime in the segment's **original** coordinate. CRT ensures that every phase tuple comes from translation by some multiple of the base period.

The refinement step immediately cuts the surviving physical sites again wherever a gap exceeds eleven. The cut is permanent in descendants, since further omissions only remove sites. This obtains smaller disjoint replay segments without paying for the product of new primes as a full state-space modulus. On each segment use [the two-best endpoint rule](https://github.com/eliottcassidy2000/math/commit/7d539ff341de484a5a944e600e037854e3182afe): for each endpoint, last-two-gap pair and lane, retain the two best different predecessor row values, since the next step vetoes only one such value. Incoming legal offsets are stored as a rolling physical bitset. Store a terminal length as length plus one so zero marks an absent predecessor. If the replay uses an initial three-gap word with no predecessor, its transition length is zero, as desired. A parent's exact lane vector bounds its descendants; a component of width \(w\) also has at most \(w-3\) transitions before doing any gap-state work. Sorting promising children before descending just raises the pruning incumbent and never changes the result.

In the exact replay, the number of dynamic scans at base level and after 19, 23 and 29 was \(22,1264,5574,1863\), respectively. The final lane-zero incumbent occurs on the subsegment \([15854,17207]\), with omitted residues \(14,14,19\) at the three added primes. Lane one has a witness subsegment \([2789,7354]\) with omissions \(17,5,26\); lane two uses \([45839,48262]\) with omissions \(6,17,20\). These are segment-and-phase witnesses checked by the replay, not prime lists.

Starts at primes \(\le23\) are handled in the linked note. At 29 the first four half-gaps are \((1,3,2,1)\), giving initial row values \(1,0\); the nonzero same-lane transition again fails. For all larger starts the omission condition is valid in half-coordinates, since multiplication by two is invertible modulo the odd wheel primes.

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/95c3141abb9c0ba4da567e977992d24bf8a10405/research/gilbreath-wheel-repeated-cut-ceiling-replay.js) runs with arguments \(\texttt{11 19 23 29}\). Later coordinates can be supplied without changing the state representation.

## Atlas transfers

- [Matched directed cuts](https://github.com/eliottcassidy2000/math/commit/9458aa4bab40418d098a4f7c77747568b119f0f5) suggest separating true physical barriers from symbolic ones. Each new omission can make an uncrossable gap even when the predecessor language is unchanged.
- [Marked-start grid lock](https://github.com/eliottcassidy2000/math/commit/9c1a9d5c2d556bcd8bda5ed34f0da5d6f512d93f) keeps the physical coordinate in a wheel comparison. The residue tuple here is expressed in the base segment's coordinate, not reset at each child.
- [The two-cover deficit](https://github.com/eliottcassidy2000/math/commit/0b80b06763dbf1d264ac0badd81858f8aaece484) keeps a common hole graph before aggregating. The saved object here is the bounded-gap component after physical deletions, not independent per-prime permission counts.

This refinement does not prove all-prime admissibility of the 151-transition path, or occurrence as consecutive primes.
