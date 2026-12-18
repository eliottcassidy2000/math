# No eight-progression placement: two translation characters force at least eleven

In the named 930-triangle complement, every noncyclic Steiner completion requires **at least eleven arithmetic-progression triangles**. The previous [physical bound of eight](./tournament-31-no-five-progression-physical-placement.md) ruled out the five-progression case. We now rule out even a zero-charge set of eight distinct progression triangles, before checking their pair intersections or the distance-inventory sieve. Since the number of progressions is 2 mod 3, the next possible number is eleven. No completion is claimed.

## Two simultaneous physical charges

As in the five-progression proof, write every unordered pair uniquely as {s,s+d}, 1≤d≤15. Use one charge h_d g^s modulo Q=1127075101516813 and another with a different vector h and root g modulo P=30319. The [standalone replay](tournament-31-no-eight-progression-placement-replay.cpp) verifies for each charge that g^31=1, Σ_s g^s=0, and all fifteen named legal starters have charge zero. These are elementary modular identities and do not require either modulus to be certified prime. Hence the progression subset of any physical Steiner completion is simultaneously zero-charge.

## Two four-subsets, each normalized independently

Split an alleged eight-subset into two four-subsets. There are 15 progression types, each with 31 translated triangles. For each four-set, choose a triangle of its lowest occurring type and translate it to its type starter. This normalization is allowed **separately** on each half: although the raw sums change, their 31st powers do not. To enumerate a superset of all normalized halves it suffices to anchor index 31a for each of the fifteen types a, and choose three further distinct indices larger than 31a. If a type repeats the enumeration may repeat the same translation orbit of four-sets, but this cannot cause a false exclusion.

Let x,y be the two modular sums of a normalized half, and write U=x^31 mod Q and V=y^31 mod P. The replay verifies x≠0, and earlier one-through-five exclusion also implies it. Opposite physical sums would have opposite U and V, since 31 is odd; these invariants do not change under the separate translations. Normalize the pair by choosing the sign giving the smaller of U and Q−U, and record that sign as a bit. Then opposite physical sums necessarily have identical normalized pair and different sign bits.

For storage the P-side power has only 979 possible values, checked by enumerating residues modulo P. Encode their indices in ten bits and retain the Q-side invariant exactly, with no hashing or rounding. The replay enumerates **70,313,565** normalized four-set records and sorts them. There are **zero** normalized keys with both signs. This excludes eight even if one allows overlapping pairs within the eight-subset. The search uses about 563 MB of RAM for the packed keys, no large disk state, and GNU C++17 exact 128-bit modular products.

This is stronger than the distance inventory: it keeps two nontrivial translation characters at the same physical chart. It says nothing about actual Steiner compatibility at eleven or more progressions.
