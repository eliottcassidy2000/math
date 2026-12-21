# Near-minimum orders in the triangular marked model

**PROVED, in the finite marked approximation model.** The [exact mixed-seam minimum](https://github.com/eliottcassidy2000/math/blob/000e8bb2433d2967783c72d94ce4a408ac067ae4/research/weil-triangular-local-model-exact-mixed-seam-and-order.md) determines not just the minimum: there is a complete list of admissible orders within any fixed O(L) window above it. The second distinct order is exactly the optimum plus **3L+12 for even L**, and plus **24(L−3) for odd L**, for all sufficiently large L of the respective parity. On the even side the runner-up changes both the period and the ideal height; on the odd side it only moves farther along the same ideal side.

Let N(L) be the minimum. As in the mixed-seam analysis, write m=L−a, h=L−b and u=h−2y≥0 after the unit/conjugation normalization. For every fixed C, all orders in [N(L), N(L)+CL] for sufficiently large L are precisely the following entries satisfying the ceiling:

| parity | (a,b) | allowed u | order minus N(L) |
|---|---|---|---|
| even | (5,4) | even u≥2 | (3/2)(L−5)(u²−4) |
| even | (3,5) | odd u≥3 | (3/2)[(L−3)u²−7(L−5)] |
| odd | (3,6) | odd u≥3 | (3/2)(L−3)(u²−9) |

The table describes distinct numerical orders, not a count of all markings of a quotient. The two even bands have no leading-coefficient ties: equality of their slopes would require an even square minus an odd square to equal −3, impossible modulo 4.

## Why no omitted parameters come close

The confinement proof in the cited minimum applies unchanged to this order window: the lower bounds on m,h and the O(L) excess imply m,h=L+O(1) and u=O(√L). On that entire range the short-word tests are exactly
    m≥L−5, 2 ceil(h/2)+6>L, h+u+4>L,
    h+|m−h|+4>L, and m≠h or h+2>L.
These come from the pure upper witnesses and the two- and four-letter mixed excursions, not from separate rail feasibility. In particular for fixed a,b they depend on u only through its parity and its lower bound from h+u+4>L. Every listed bounded u is realized on the normalized side once L is large.

For even L the six-step bound gives b≤5. With b=5, the mixed inequalities exclude a=4 or 5, and with b=4 the largest a is 5. For b≤3 the score a+2b is at most 11. Thus only (5,4) and (3,5) attain the best score 13. For odd L the bound gives b≤6; at b=6 the mixed inequalities force a≤3 and for b≤5 no score above 13 survives. Thus (3,6) is uniquely best with score 15. A smaller score costs Ω(L²) in the order (3/2)m(3h²+u²), since u²≥0 and the winning imbalance is constant. It cannot enter a fixed O(L) window. Within a winning-score pair the positive u² term forces u=O(1) in that window. Subtract the exact winning order to get the table. In particular, for even L the next offset on the winning side would cost 18(L−5), exceeding the other band's first gap 3L+12. For odd L the next permitted u is 5 and costs 24(L−3).

This is an ordinary word-test overlap in a finite quotient of the marked clock, not a finite Cayley-table encoding into iterated Aut. It gives a size margin before ceasing to be optimal, not an unrestricted group's stabilization bound.
