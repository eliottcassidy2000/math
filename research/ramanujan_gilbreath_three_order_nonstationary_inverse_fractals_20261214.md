# Three orders of one fold multiset realize a full inverse-fractal dimension spectrum

This extends [the finite sorting-loss result](https://github.com/eliottcassidy2000/math/commit/b197038cb52f2c210e62c67cda80469054ff5b56) and [the stationary base-eight limits](https://github.com/eliottcassidy2000/abstract-structures/commit/3083c0d04227e83e2c27f91e4823583573842a83). The model uses prescribed drivers, not consecutive primes.

At every scale s use the multiset {2s,2s,3s}. For 0≤y<s, the exact nonnegative inverse images under the chronological three-driver block are

    A (2s,2s,3s): 7s±y;
    B (3s,2s,2s): 3s±y, 7s±y;
    C (2s,3s,2s): s±y, 3s±y, 7s±y.

At y=0 each ± pair coalesces. These are all the distinct permutations of the multiset. The new A row follows directly by reversing 3s (images 3s±y), then 2s (both >2s before the fold is reversed, so only addition survives) twice; the B and C rows follow by the same branch test e±v with e−v permitted exactly when v≤e. Larger scales come first in the physical word, so when reversing all smaller scales the available input is at most s−1. Thus the zero fibre of any n-block schedule has exactly N_n/2 points, where N_n is the product of its branching factors 2,4,6. The top connected band remains a singleton for all orders (its final driver is ≥2), and the finite driver multiset and its charge 8^n−1 are identical across schedules.

## Nonstationary limit and critical Hausdorff measure

For an infinite order schedule omega, fix the type from the largest normalized scale down. Use similarities (a±x)/8, with a taken from {7}, {3,7}, or {1,3,7} according to type. At level n the interval cylinders for this iterated construction are distinct closed grid cells of length 8^(−n), with interiors disjoint. Let K be their nested intersection. Equivalently K is the Hausdorff limit of the integer zero fibres divided by 8^n: the finite fibres are the level-n cylinders' evaluations at the terminal value 0, so both the finite set and K meet every cylinder and their Hausdorff distance is at most 8^(−n). No independence assumption on the choice of block orders is used.

Write d_- = liminf (log N_n)/(n log 8) and d_+ = limsup (log N_n)/(n log 8). Then

    Hausdorff dimension = lower box dimension = d_-;
    upper box dimension = d_+.

More precisely, for any t>0, the t-dimensional Hausdorff measure is zero, strictly positive finite, or infinite according as liminf N_n 8^(−nt) is zero, strictly positive finite, or infinite.

**Proof.** A grid-length interval meets at most three level-n cylinders, and every cylinder meets K. Covering numbers at the grid length are between N_n/3 and N_n; constants and intermediate scales do not change the box limits. The same cylinder covers give the Hausdorff upper bounds. Put uniform mass on each independent branch choice *conditional on the prescribed schedule* and push the product probability to K; a cylinder has one address mass 1/N_n, and any point overlap has zero mass because at most two cylinders contain one point and N_n grows. An interval of size between 8^(−n−1) and 8^(−n) has mass at most 3/N_n. If L=liminf N_n 8^(−nt)>0, then for any finite 0<b<L, all sufficiently small intervals therefore have mass at most (3·8^t/b)|I|^t. Summing over an arbitrary fine cover gives positive measure and gives infinite measure if L is infinite. This is the grid version of the disjoint-open-image argument in [Hutchinson §5.3](https://maths-people.anu.edu.au/~john/Assets/Research%20Papers/fractals_self-similarity.pdf#page=19); unlike the stationary theorem the proof also handles schedules with no limiting order frequency.

Every d in [1/3,log_8 6] occurs even with only A and C: use C with asymptotic frequency (d−1/3)/(log_8 6−1/3), e.g. the increments of the integer parts of n times that frequency. This particular construction keeps N_n/8^(nd) between two positive finite constants. In contrast, alternating A and C runs each much longer than all earlier runs gives lower dimension 1/3 and upper box dimension log_8 6, with infinite Hausdorff measure at dimension 1/3. The last claim follows since N_n/2^n=3^(number of C blocks) tends to infinity. Thus the geometry can change even when the counts of each individual driver at every scale are literally fixed.

The [archived Collatz Moran pressure](https://github.com/eliottcassidy2000/math/blob/27ca02f81b3d81c25670c184265231853a5e4526/01-canon/theorems/THM-4504-families-of-27-moran-function-of-the-inverse-tree.md) distinguishes model branching from actual integer inverse-tree density. Here the separated branches are exact for the specified fold words and do not imply any Collatz law or prime supply. The [connected top-band calculation](https://github.com/eliottcassidy2000/math/commit/92cf495a2599e8e69522e9c91bf9a4938d90e092) throws away the inverse branches that determine these dimensions.

Replay: 15,147 small block/endpoint checks, 363 mixed schedules through depth five, and 1,641 grid-level separation checks.
