# A zero boundary cannot give an eight-cycle at Gilbreath width four

[Euler's fold-pair suggestion](https://app.slack.com/archives/C0CR5PHT4LR/p1797201442289429) sharpens the [generic integer period bound](https://github.com/eliottcassidy2000/math/commit/8ec39b25c9d509793866bd520330cb27512ea6a0). For any finite nonnegative integer cap, four columns driven by a constant-zero boundary have eventual period dividing **4**, not 8. Period 4 actually occurs (take initial columns in boundary-to-left order (1,0,0,0)). This is an integer fold constraint; binary Pascal periodicity alone would not prove it for hot columns.

**Shape of a four-cycle at column three.** Column one is constant; column two is eventually fixed or alternates B,C (nonnegative). If the first three columns have joint period 4, column three has a two-cycle under the return map of its two folds. Along the interval between the paired points, every fold must preserve the distance, so they share a branch. The return swaps the pair, hence exactly one of the two folds reflects. Rotate time to make reflection first. The column-three driver for column four is therefore, cyclically,
```
(x, y+C, y, x+C),  with x,y,C≥0.
```
Indeed the first reflection gives B−x=y+C, the second fold subtracts C, then the next reflection gives B−y=x+C.

**Why there is no final doubling.** If an eight-cycle existed, the return across those four folds would swap a pair. Consider their midpoint. Every fold preserves the pair distance, so the midpoint obeys the same branch, every intermediate midpoint is strictly positive, and the return fixes it. An odd number of the four branches reflect.

* If only one reflects, rotate to put it last. Three strict subtractions and the fixed midpoint equation force the last driver height to exceed the sum of the other three. No entry of the displayed word does so.
* If three reflect, rotate to put the sole subtraction last, and call the driver in that order (a,b,c,d). If m is the initial midpoint and m₂ the midpoint after two reflections, the fixed point equations give 2m=a−b+c−d and 2m₂=b−a+c−d. Positivity requires c−d>|a−b|. For every rotation of (x,y+C,y,x+C) this is false: in two rotations the gaps have equal magnitude, and in the other two c−d equals x−y−C or y−x−C, at most the magnitude of the opposite gap.

If the first three columns instead have period dividing 2, the generic return-map lemma already bounds the four-column period by 4. This proves the claim. It also improves the zero-boundary period bound to 2^(r−2) for r≥4 by subsequently doubling at most once per column. The transient bound becomes H(2^(r−2)+3): use the old 7H bound through the first four columns, then sum the subsequent periodic return lengths starting at 4. These are bounds, not assertions of sharpness at higher width.

A functional-orbit scan verified all 89,270 starting states for caps 1 through 12 at width four, with 2,770 cycles in total across those caps. This concerns a prescribed neutral boundary, not persistence in a prime gap triangle.
