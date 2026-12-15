# The mod-52 guard at the 282 gap does not need a uniform seven check

In the [four-anchor mod-52 result](https://github.com/eliottcassidy2000/math/blob/ddd353c2a5fd0aefdef23e50cecfbc37527ddecf/research/gilbreath_282_guard_mod52_and56_without_exact_marks.md), keep the same ordered residues, anchor labels, and 30-cell guard. Exclude only 3,5,11, not 7. There are two left lifts and 23,040 right lifts, so 46,080 increasing words. The sole left alternative moves the raw label at offset −21 by +52.

**All 46,080 pass the designated guard and are cold on the observed strip at depth 245.** There are exactly two depth-235 rows, with multiplicities 17,280 and 28,800. They must be the original two rows: the old fiber is contained in the new and already contains two, so no new folded row was introduced. Consequently the old optimal guard cost of 30 remains valid and sharp for the larger fiber. The actual row anchors the lower bound, and equality of the folded row sets gives the same joint upper bound.

To reproduce, in the [standalone replay](https://github.com/eliottcassidy2000/math/blob/08627d4ea1b061b758b5e7399f5a78f4b47358e5/research/replays/gilbreath_282_guard_without_exact_marks.js) replace the data list by `[[52,[3,5,11],true,46080,[17280,28800],[282]]]` and increase the lift cap from 10000 to 50000 in both calls in the loop. The loop then checks the full guard and recomputes its common hot-cell union. No changed label is asserted to be prime; the certificate tests all ordered words allowed by the smaller wheel.

## Alternative three-prime wheel

Keeping {3,5,7} instead of {3,5,11} also works. The original left lift is unique; its 20,736 right lifts give the original two rows with multiplicities 4,536 and 16,200. Every lift passes the same 30-cell guard and is cold on the observed strip at depth 245. The corresponding replay data line is `[52,[3,5,7],true,20736,[4536,16200],[282]]`, with the same increased enumeration cap. These two successful weakenings do not imply the intersection wheel {3,5} works: the two omitted constraints may interact.
