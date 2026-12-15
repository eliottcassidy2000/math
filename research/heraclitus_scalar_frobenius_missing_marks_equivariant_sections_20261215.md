# When missing scalar Frobenius marks admit a multiplicative section

The [incoming-depth order](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb182053261532784e83239247e9d287ce6e8177/notes/project-zeros-scalar-frobenius-incoming-depth-maximal-order.md) determines how many digits must live on each edge. The [projected-order calculation](https://github.com/eliottcassidy2000/math/blob/604a5ba9650fa41394f64e8ba0d357e314534604/research/scalar_frobenius_order_return_depth_and_cycle_obstruction_20261215.md) then tests which values on retained marks actually occur. Lifting every *allowed sheet of values* is weaker than lifting them all by one unital multiplicative map commuting with every Frobenius.

## General retraction criterion

Let X be finite, with commuting return maps rho_p whose only cycles are fixed points. Let S be a nonempty invariant subset. Write R_X for the maximal split scalar order in the incoming-depth theorem and R_S for the intrinsic order. Restriction s:R_X→R_S has a unital ring section commuting with all Adams operations iff the inclusion S⊂X has a set retraction r:X→S commuting with every rho_p.

Necessity: tensor the section with Q. A unital homomorphism Q^S→Q^X is exactly pullback by a set map, since every coordinate projects onto a single primitive idempotent; restriction forces that map to fix S. Commutation on functions is equivalent to commutation on points.

Sufficiency: if r(x) is nonfixed by rho_p, every incoming rho_p path at x maps to an incoming path of the same length at r(x). So the ambient edge exponent at x is no greater than the intrinsic exponent at r(x). If r(x) is fixed, the pulled-back edge difference is zero. Thus r* sends R_S into R_X at every prime and gives the desired section. This also proves there is no extra integral obstruction once a rational point retraction exists for these maximal orders. It does not assert the same for a smaller character lattice.

## One clock: the full incoming depth is exact

For one active prime, an invariant S has such a retraction precisely if each retained **nonroot** has the same incoming depth in S as in X.

Necessity follows by mapping a longest path and using inclusion for the reverse inequality. For sufficiency, work in each rooted tree (every root in a component meeting S lies in S). An omitted branch attaches to S at a retained vertex y. If y is a root, send the entire omitted branch to y. Otherwise select a longest downward path in S from y. Its length is the entire incoming height of y by hypothesis. Send each omitted descendant in that branch to the point at its distance below y on the chosen path. Those assignments commute with the parent operation. Components with no retained marks can be sent to any retained root.

In fact the one-prime restriction is onto the intrinsic order exactly under the same condition. If a retained nonroot has lost height, take intrinsic forest-difference coordinates with just that edge active at its intrinsic precision, violating the ambient exponent. Conversely a section proves surjectivity.

## Independent clocks on a Ferrers board: only whole axes can survive

Let X be a finite nonempty down-set of nonnegative integer vectors. Each active coordinate i has its own distinct prime clock rho_i, which decreases that coordinate by one when positive and fixes the others. Then the split scalar restriction admits a section **exactly for the marks S=X∩Z_{≥0}^J**, the full coordinate slice on some subset J of axes, and the section is unique.

To see this, iterating the other clocks until their coordinates are zero gives projection onto the i-th axis. Any r commuting with the clocks therefore has each output coordinate depending only on the input coordinate on that axis. Its restriction r_i to the full interval along that axis is an idempotent commuting with decrement. If its image has maximum c strictly between 0 and the axis length, it fixes c, but commutation at c+1 would require r_i(c+1)=c+1, impossible. Hence each r_i is identity or constant zero. All such coordinate projections stay inside X by downward closure and commute with the full family. In the owner’s Ferrers-diagram language, keeping a single positive mark on every axis forces retention of the entire board, not just its legs.

The first obstruction is the square X={0,1}² with S={00,10,01} and clocks deleting bits 1 and 2. Restriction onto R_S **is** surjective: at the two respective distinct primes, the only new condition when restoring f(11) is congruence to f(01) and to f(10), respectively, so CRT supplies every integral lift. But no single multiplicative equivariant section exists. At the missing point, the two clock projections would have to land at 01 and 10 respectively, and no retained point does both. At primes 2 and 3 one may even take the additive section f(11)=3f(01)−2f(10); it is neither a ring map nor an equivariant section. This obstruction is separate from a mod-p character-lattice sum: it already occurs at distinct primes, with no extra divisibility in the projected scalar order.

The necessity of independent clocks is literal: if both bit deletions are replaced by one clock sending every point to 00, the same three marks do admit a section, e.g. assign 11 to 00.

This is a scalar comparison criterion, not an identification with the [shared-choice projective Lean endpoint](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff978a1f237646e8a5b15569578ec1b694ccc4c7/sources/heraclitus-project-zeros-three-node-shared-representatives-small-primes-20261215.md). In particular an additive interpolation or a separate lift at each prime cannot be cited as a multiplicative joint transport.

[Independent finite replay](heraclitus_scalar_frobenius_missing_marks_equivariant_sections_20261215.js) exhausts 18,815 ordered rooted-forest/invariant-set pairs on at most six points and 155 small Ferrers-board/invariant-set pairs, using a direct retraction search rather than assuming either criterion.
