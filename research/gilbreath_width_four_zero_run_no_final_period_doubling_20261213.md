# Width four: neutral integer runs cannot double the period to eight

For the ordered four-column strip with a zero boundary, all integer orbits eventually have period dividing **four**, at every height cap. This sharpens the possible period eight in the generic [neutral-run compression](https://github.com/eliottcassidy2000/math/blob/8ec39b25c9d509793866bd520330cb27512ea6a0/research/hardy_gilbreath_neutral_run_compression_20261213.md). It is an integer fold obstruction, not just the [Pascal XOR period](https://github.com/eliottcassidy2000/math/blob/27122652d0329f3eefaabfe135035b8915b92f1f). Ramanujan suggested inspecting the paired folds when the three-column prefix has period four.

## The fourth-column driver on a four-cycle

Column one is constant. Column two eventually has period dividing two. If the first three columns have period at most two, the general fold lemma makes the fourth period at most four, so consider least period four. The alternating driver of column three must be b,c with b>c≥0 after choosing the starting phase, since repeated identical folds have period at most two.

Over two ticks, the scalar map is T(h)=||h−b|−c|. A two-cycle of T is isometric, so each fold preserves the distance between its two distinct states. Both states therefore lie in a single branch of each fold, and T must reflect their interval. When b≥c, the possible negative-slope pieces of T are the intervals [0,b−c] and [b,b+c]. The second maps to [0,c] and cannot contain a distinct reflected pair in its own domain. On the first piece T(h)=b−c−h. Write the two interlaced even-phase heights as x and d with x+d=b−c. The full four-tick driver presented to column four, in order, is
```
(x, c+d, d, c+x),    x,d,c≥0.
```

## Disallow a reflection on every branch

A two-cycle of the four-fold map would preserve the distance between its two states at every intermediate fold. Follow their midpoint m. Each fold must have one common sign for both states, and its midpoint output must be **strictly positive** (at least half the positive interval length). A composition that exchanges the two states has sign product −1, so there are only eight candidate words. For a fixed sign word let F_i(h)=sign_i·(h−driver_i), write the composition as −h+K, set m=K/2, and propagate 2m through the same affine folds. In each case the table gives a midpoint output that is nonpositive:
```
signs   output index (1-based)   doubled output
-+++           4                 -2d-2c
+-++           1                 -2x
++-+           2                 -2x-2c
---+           4                 -2c
+++-           2                  0
--+-           1                  0
-+--           2                 -2c
+---           3                  0
```
This rules out every reflection, so the eventual fourth column repeats after the third column's four-tick clock. A binary example already gives period four, e.g. start (1,0,0,0), so the cap-independent period bound is sharp.

## Exact finite zero-run representative

Enumerate all states at each cap H=1,…,22 using next(a,b,c,d)=(a,|b−a|,|c−b|,|d−c|). On each functional-graph walk, record distance μ to its cycle and cycle length λ. A state at the end of any zero run has an equivalent representative of length at most μ+λ−1, and this is the largest necessary length for that start because all states up to that index are distinct.

At H=5 the maximum is **12**, not 42: a state attaining it is (5,4,5,0), with μ=9 and λ=4. The exhaustive values of the maximum for H=1,2,3,4 are 3,6,9,10. For every inspected H=4,…,22 the exact maximum is 2H+2. No general formula for the transient is asserted. The all-cap theorem is the prohibition of period eight. For width five, the period-dividing-four classification of a width-four *driver* needs more than this proof; the general lemma still allows doubling there.

The branch test keeps the signed affine lift of each folded path instead of treating equal endpoint parities as equivalent. The [integer route curl](https://github.com/eliottcassidy2000/abstract-structures/commit/fc27888cfd3a9328609eedf1a18658a537656d54) is the parallel loss-of-sign example. These are exact statements about neutral inputs and don't predict how long actual prime drivers stay binary.
