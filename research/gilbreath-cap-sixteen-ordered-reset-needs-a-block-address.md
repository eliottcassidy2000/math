# Cap sixteen: ordered valves no longer force the third reset

The [cap-eight ordered two-reset theorem](https://github.com/eliottcassidy2000/math/blob/58b5d9eed8a881e315679f3b420101df2e7156d3/research/gilbreath-cap-eight-ordered-two-reset-and-wall-machine.md) has a sharp failure at the next scale. At cap sixteen, the even top tapes (8,4,2) and (8,4,14) have the same complete valuation list (3,2,1), and their exact wall drivers are respectively (8,4,2) and (8,4,6). From all eight odd starts the first collapses to {1}, while the second leaves {3,5}. Three is the minimum width for all three first marks to appear.

## Exact third gate

Suppose the first top 8 precedes the first top value 4 mod 8, which precedes the first top value 2 mod 4. At the first 8 the possible odd wall set becomes {1,3,5,7}; before the next mark this set is transported to itself by 0 and 8, because a prior top 8 precludes a driver 16. At the first 4 mod 8 mark the driver is exactly 4: the rightmost earlier 8 folds 4 or 12 to 4 on the new endpoint's extreme path, after which the remaining siblings are 0 or 8. The wall set becomes {1,3}.

For the subsequent prefix before the first 2 mod 4, all drivers equal 4h with h=0,1,2,3. Store the possible wall pair as {4q+1,4q+3}, initialized q=0 at the second reset. Each such driver sends q to q−h if q≥h, and to h−q−1 otherwise. At the first 2 mod 4 the driver is 4h+2; **the wall synchronizes iff h=q**. In the passing case the common height is 1; in the failing case the two outcomes are 4|h−q|−1 and 4|h−q|+1. Thus the right datum is the position of the pair as well as the incoming valuation. For example (8,4,16,2) moves the pair out to {5,7} before its driver 6, which does synchronize it.

The incoming driver must be 2, 6 or 10, never 14. On the extreme path from the new input, before the rightmost older non-{0,16} entry the siblings are 0 or 16 and can only complement the input. The sibling that first contains that entry has its value (4,8 or 12), since it is at an extreme and all other inputs there are 0 or 16. This sends {2,6,10,14} into {2,6,10}. Thereafter the maximal-colour lemma excludes 16 in every remaining sibling, and all 0,4,8,12 folds preserve {2,6,10}.

Exact finite replay over 117,768 ordered prefixes of length ≤8 was supplementary; the gate and counterexample are exact without a depth cutoff. Among the prefixes, each driver 2,6,10 occurred with and without a reset.

This is a cap assumption, not a claim about consecutive-prime inputs. As in the [cap-four maximal-colour lemma](gilbreath-cap-four-maximal-colour-and-odd-wall-reset.md) and the [first-hit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md), retain the named address, not just the fact that an eligible color has appeared.
