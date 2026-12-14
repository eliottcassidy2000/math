# Seventeen adaptive reads with two permanently unreadable Fermat slots

**Exact result.** On the existing 31-slot bank (21 slots modulo 2521 and 10 modulo 274177), the phase modulo 20,160 can be recovered in **17 adaptive reads** when up to two slots are permanently unreadable, erased reads are flagged, and every received bit is correct. The tree never queries a slot twice, even after an erasure. This closes the fault model left out by the [transient-reply retry result](https://github.com/eliottcassidy2000/math/blob/85b9ce0827cef84ac4871128b420b8feca7ec9d5/research/fermat_phase_twenty_adaptive_original_31_20261214.md); its retry strategy itself does not tolerate permanently unreadable slots.

## State and certificate

A state is the set X of phase words agreeing with all received bits, the set M of never-used slots, and the remaining read budget r and erasure allowance e. A query at slot k gives three possible transitions:
```
reply 0: (X restricted to bit 0, M minus k, r−1, e)
reply 1: (X restricted to bit 1, M minus k, r−1, e)
erasure: (X unchanged, M minus k, r−1, e−1), when e>0.
```
In the third case it is essential to remove k even though no phase was eliminated. An adversary could spend the remaining e erasures first; hence the necessary bound |X|≤2^(r−e), applied on both clean children. Sort allowed nonconstant queries by the larger clean child size and try them in that order. Choices made during the search are accepted only when *all* legal children give a tree. Query-width limits save search effort and are never used as lower bounds.

The [exact replay](https://github.com/eliottcassidy2000/math/blob/efc855de4698f42eab587b36bf87da11cef2df29/04-computation/fermat_phase_permanent_erasure_seventeen_20261214.cjs) generates the words directly from the public 31-slot bank, by combining the 1,260 and 64 local phases with matching mod-four residue. The first query is **211838 modulo 274177**. Independent simulation checks all **3,104,640** phase/erasure-position choices, including no erasure, each single position, and each pair of positions, rejecting repeated queries or an incorrect leaf. Worst-case depth is exactly 17. Simulation by chronological positions suffices: for any fixed unavailable set, its flags along the distinct-slot path occur at at most two positions that are included in this check. In fact, the proof tolerates flags chosen adaptively, since a permanently erased slot is never revisited.

For the lower bound, no information is lost by forbidding repeats: with this permanent no-lie model the result is already known for each queried slot. The adversary can erase the first two distinct slots irrespective of the phase. With sixteen reads, at most fourteen unflagged bits remain, fewer than required for 20,160 phases.

## Where the inventory fails entirely

Two phases with offset coordinates 12,609 and 7,361 (actual exponents n=12,617 and n=7,369 in the replay's n=8+offset convention) agree everywhere on the bank except at **724, 1623, 961** modulo 2521. Erasing those three slots makes the phases indistinguishable regardless of the number of adaptive reads. The same pair rules out **one permanent erasure and one wrong reply simultaneously** on this bank: erase one of the three differing slots and choose a reply word agreeing with one phase at one remaining differing slot and with the other at the other. Each phase then requires only one wrong reply. The answer transcript can be identical even under adaptive queries.

The result concerns recovery of a phase from this inventory. It is not a primality test, and it leaves the 19–20 adaptive bracket for one wrong reply with no erasures unchanged.

## The one-erasure intermediate case

The same state search at depth sixteen with erasure allowance one yields a tree on the original bank. [Independent replay](https://github.com/eliottcassidy2000/math/blob/f474dd05652ebe360774d0b3dc5cb356b1c168d6/04-computation/fermat_phase_permanent_erasure_sixteen_20261214.cjs) checks 342,720 phase/flag-position choices with no slot retries. Erasing the first slot yields the matching lower bound. Together with the inherited clean case, the optimum is 15, 16, 17 for zero, one, and two permanently unreadable slots, in agreement with the [independent permanent-erasure experiment](https://github.com/eliottcassidy2000/math/blob/a857c28ebc78aa846487e3bcb00ab4661d52c948/research/fermat_phase_two_permanent_erasures_exact_seventeen_erdos_20261214.md).
