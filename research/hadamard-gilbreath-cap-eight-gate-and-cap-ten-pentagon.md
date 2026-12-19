# The gap-eight parity gate and the first pentagon carry at gap ten

Extends the [gap-six actual-prime gate](littlewood-gilbreath-cap-three-pascal-carry-and-prime-gate.md) and the [maximum-value ancestor observation](https://github.com/eliottcassidy2000/abstract-structures/blob/3cce6e1c9d40a2bf4a1d42cb92ec591a7d5acc30/abstract-concepts/gilbreath-cap-three-all-parity-fibers-exact-degree.md). Let the top row consist of **half** the differences between successive prime labels. The labels need not be consecutive primes for the universal implications; the examples below are genuinely consecutive. Assume the prime labels are all greater than 3.

An integer triangular difference array with cap C reaches C iff the relevant input interval uses only 0 and C and the corresponding scaled binary apex is one. Indeed a difference of C forces its two parents to be 0,C. If a complete row consists of 0,C with at least one C, these parent constraints propagate along that row. Repeat back to the top; the last step is exactly XOR on a binary tape.

## Actual gaps at most eight

If all actual gaps are in {2,4,6,8}, the first half-gap difference row has cap 2. A difference of 3 would require gaps 2 and 8 consecutively in either order; both are 2 mod 3, forcing a multiple of 3 among the three prime labels. Therefore:

- Any cone with mixed half-gap parities has apex exactly the Rule 90 bit at every positive depth: height 2 could occur only if the first derived row used exclusively 0 and 2, which forces a constant top parity.
- On pure odd half-gap parity the top heights are 1 and 3; the positive-depth apex is 2 times the Pascal bit marking gaps 6.
- On pure even half-gap parity the original gaps are 4 and 8. Each appears with nonzero and opposite increments mod 3, so equal successive increments violate the prime constraint. They must alternate, giving a constant first row 2 and apex zero at every depth≥2. The finite depth-one exception is real: (89,97,101) has gaps 8,4.

Thus at depth at least two the only hot cap-eight cones use gaps 2 and 6 alone; introducing 8 gives no new hot cone beyond one row.

## Actual gaps at most ten

With half-heights 1,...,5, the first derived row never has height 3: both pairs (1,4) and (2,5) would put two equal nonzero increments mod 3 on successive prime edges. So the first row is in {0,1,2,4}. If a positive-depth apex at depth≥2 were 4, then the first derived row must use only 0 and 4 with some 4. The original top would then use just half-heights 1 and 5; gaps 2 and 10 must alternate (each type separately has nonzero mod-3 increment). Its first difference row is therefore constantly 4, ruling out 4 at later depths.

At depth≥2 the height-3 carry is now completely characterized. In the entire top cone, consecutive half-heights must trace edges of the **5-cycle** 1–2–3–4–5–1, and the Pascal bit of the closing edge {1,5} must be one, at depth one less. Indeed the second derived row is capped at 3. The maximum principle forces that row in the cone to be binary {0,3} with a live site. Its parent first row, with permitted values {0,1,2,4}, must then use only 1 and 4, since these are the only pair separated by 3 and zero differences propagate equality. Conversely a first row of values 1 and 4 is 1 plus 3 times the named binary edge word, and every further fold obeys the scaled Pascal rule. The cycle is an exact recognition graph for the high carry; it is not the claim that every graph walk is prime-admissible.

The first threshold is sharp: consecutive primes (181,191,193,197) have half-gaps (5,1,2). The path takes the closing edge and then a short edge; the two rows are (4,1), then 3. It is mixed parity and its ordinary Pascal reading alone gives 1. This is a local cone, not the wall rooted at 2. No global prime-gap cap or cooling hypothesis is implied.
