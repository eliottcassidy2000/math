# Infinite anchored tapes can keep the actual wall chart mod 4 and diverge

The [right-edge replacement theorem](https://github.com/eliottcassidy2000/math/blob/518a44bb88b7a03a7ec17d9a893bf8c99afe3134/research/gilbreath_actual_wall_last_prime_mod4_chart_countermodel_20261214.md) keeps a whole chart at one depth and proves that the actual prime wall has infinitely many positive wall comparisons, using binomial inversion and Shiu. An online construction joins those local replacements into one infinite object. Unlike the [interior-only anchored lift](https://github.com/eliottcassidy2000/math/blob/e11507c77b8e830bbc1cdbf456eab3a0a6d50948/research/gilbreath_exact_first_gap_anchored_interior_lift_rank_20261214.md), this construction keeps the **actual wall** lower chart too.

**Theorem.** Fix any finite initial prime-gap prefix starting with the gap 1 and any multiple L of 8. There is an infinite positive integer gap tape extending that exact prefix, congruent coordinatewise mod L to the actual prime gaps, with the same entire situated difference array modulo 4, for which the exact wall heights tend to infinity. In fact, beyond a finite initial interval both the gaps and the wall heights can dominate any prescribed finite-valued lower bounds at each index. Its cumulative labels agree with the prime labels modulo L. It is not asserted that those cumulative labels are prime or consecutive.

## Two-stage local lift

At depth n the earlier tape is already fixed. Its known right-edge drivers above the final wall comparison are A_0,...,A_(n−2); the final driver is the previous wall height w. Write S=ΣA_t. If the new input gap is x=S+z with z a positive even integer, then each interior comparison along the new right diagonal has strictly positive difference and leaves final right-neighbor height z. Prescribe x modulo L by taking z≡x_prime−S mod L. The chosen class is even; the smallest positive representative z_0 lies in [2,L].

All situated interior cells automatically agree mod 4, because even differences have the same residue after negation. The two orientations at the odd wall difference give different residues mod 4, so copy the reference orientation:

- At a positive wall comparison, choose z in the designated class as large as necessary. The new wall height is z−w and can fund an arbitrary future finite run.
- At a negative comparison, choose z=z_0<w. The next wall height is w−z, so at most L units are spent. If one also wants the new gap x to exceed g, take the smallest z≥max(2,g) in the class, spending at most max(2,g)+L.

In both cases wall mod 4 is preserved inductively, since the previous wall and the new even neighbor residues match the prime chart. Later insertions never change the already verified part of a diagonal (the cell at row t and column i depends only on inputs i through i+t).

## Infinite realization and necessity

Follow the actual tape through the next positive comparison, keeping earlier gaps exact. From that comparison onward each positive time n is followed by a finite run of negative times, up to the next positive time. Fund the whole run in advance: select the positive new height greater than the largest desired wall lower bound in its run plus the sum of the upper bounds on negative-step spending, choosing the gap at that positive time to meet its own lower bound as well. The reserve guarantees every selected z stays strictly below the current w. The reference positive comparisons occur infinitely often by the linked theorem. Taking the per-time lower bound to be n makes the synthetic wall diverge. An arbitrary finite prefix, arbitrary initial lower-bound transient, and simultaneous prescribed gap lower bounds are allowed.

Conversely an infinite chart with only finitely many positive wall comparisons cannot have a divergent wall in its exact mod-4 fiber. After the last positive time all wall heights are positive odd and nonincreasing, because the mod-4 chart forces the negative orientation. Thus, for this observer, infinite positivity is exactly the criterion for a divergent continuation with any compatible finite prefix. This is an obstruction to proving Gilbreath from that observer, not to the actual consecutive-prime statement.

## Archive transfers

[Permanent anchored face-parity bounds](https://github.com/eliottcassidy2000/abstract-structures/commit/d309c067dc5015066fedab24a3a0ccbc2c99c66a) suggest transporting the actual anchor rather than resetting it independently at each scale. [Interval reset clocks](https://github.com/eliottcassidy2000/abstract-structures/commit/d4f668569199b6d0fe3c07fb428433c40030dac5) suggest distinguishing a fresh unlimited budget from the bounded losses within one run. [Measured span fibers](https://github.com/eliottcassidy2000/abstract-structures/commit/a2a010e8579f5d54a0908384576697d368ba428d) suggest proving nonidentification within a common fiber without transferring it to the real prime tape.
