# A prime overlap can hide the final carry from every modular row

This combines the [delayed comparison alias](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md) with the [common-driver straddle budget](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md). A return to the same residue is not needed: the residue diagrams can agree everywhere, including at a split with different integer apices.

## Actual consecutive primes

Take the two lists

    6510967  6511003  6511007  6511013  6511019  6511027  6511031  6511033  6511049
   10435531 10435543 10435547 10435553 10435559 10435567 10435571 10435573 10435589

They agree positionwise modulo 12 and have common right half-gap tape (2,3,3,4,2,1,8). The left seeds are 18 and 6. The common driver is (2,1,1,0,0,0,5); the first six comparisons all fall on the same side and subtract total 4. Thus the left values entering the final fold are 14 and 2. They emerge as 9 and 3. All seven previous half-gap rows (including the top) have matching comparison signs wherever a comparison produces the next row before the apex, and **every row including both apices agrees modulo 6**. In particular the complete parity diagrams are the same. This is an interior overlap, not a counterexample on the prime-2 boundary.

Modulo 12, another pair of depth five in the replay has left seeds 33 and 9, common right tape (3,3,1,3,15), and apices 18 and 6. The replay checked eight pairs by trial division and all entries of their difference arrays. The search was bounded; no extremal-depth claim is made.

## Exact cost of staying invisible, even after many folds

For two tracks x,y and common driver b, write D=|x−y|. A strict straddle means b lies strictly between x and y. Only a strict straddle can decrease D, in which case the loss is 2 min(|x−b|,|y−b|). If both before and after the two values are congruent mod M, that minimum is a positive multiple of M/gcd(2,M). Consequently write c=2/gcd(2,M). In a run of continuous residue agreement that starts at distance kM and ends with distinct tracks, s strict straddles require

    k >= 1+c s.

This is simultaneously sharp for every M≥2 and s≥1 on positive integer half-gap tapes. Start lower and upper tracks at positive a and a+(1+cs)M. At each step choose b=min(x,y)+M/gcd(2,M). All s straddles stay invisible and the final separation is M. Any finite prescribed positive driver list is realizable by an integer right tape: reconstruct rows from the bottom, prescribing each row's first entry and taking successive cumulative sums of the already reconstructed next row. This uses positive inputs and ordinary absolute differences throughout.

For adjacent lifts (k=1), an opposite-sign fold either exposes the difference in the next modular row or merges the integer states permanently; it cannot hide two distinct successors. For the first non-merging invisible straddle the sharp initial separation is 2M if M is even and 3M if M is odd. Both the mod-6 and mod-12 prime fixtures above attain the even bound.

## When the existing modular reads suffice

If an *exact* right tape is shared and the original unknown left seed is known to lie in a known interval of diameter strictly less than (1+c)M, then for each residue transcript, all nonmerged surviving histories have the same strict orientation whenever any two of them differ strictly across the driver. More precisely, any pair that straddles while their entire modular transcripts agree must merge by that step, by the sharp bound above with s=1. Thus among distinct output heights the modular record cannot silently switch the strict branch. This statement does not make residues determine the integer height. It says exactly where a threshold-based certificate may compare charts without paying for a new direction bit. For multiple residue registers use their lcm; the parity factor belongs to that combined modulus, not to each register separately.


## Read the direction only on the 2-torsion rows

Given the exact common driver b_r and a residue transcript z_r mod M, let w=z_r-b_r. In a strict comparison, the next residue must be w or -w. If the transcript is consistent and 2z_(r+1) is nonzero mod M, exactly one sign is possible and requires no mark. A tie is impossible on those rows. If 2z_(r+1)=0, both signs pass the modular comparison; a tie can occur only when z_(r+1)=0. The mod-6 prime fixture splits precisely at the nonzero order-two residue 3. For odd modulus only the zero row permits this ambiguity.

This gives an exact reverse decoder on an interval when the final *integer* height is marked: start with that height, and at row r propose b_r plus or minus the current height; deduplicate the two proposals at height zero, reject negative values and values outside z_r, and apply the seed interval at the top. Every accepted path is one distinct physical seed, since the forward recurrence is deterministic. If t rows have 2z_(r+1)=0, at most 2^t seeds survive. This combines the binary comparison read with the exact one-dimensional lift only where they are jointly ambiguous; it does not identify distinct final integer heights from one residue. It is a finite p-local gluing test, not an absolute shtuka.

[Independent prime-list replay](https://github.com/eliottcassidy2000/math/blob/61d29210bcb5085ce158a5f8175fa7b098fc6c84/research/gilbreath_invisible_straddle_sharp_budget_20261214.js).
