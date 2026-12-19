# The first shared-line loop is a scalar peak: exact Rule 90 rigidity

Continue the [plane-filtration compiler](./plane-flag-gilbreath-compiler-and-conflict-graph.md), [Gauss's outerplanar winner graph](https://github.com/eliottcassidy2000/math/blob/187a5c6427172055f50f1df40e13171f35e20fa3/research/gauss-gilbreath-winner-graph-outerplanar-loop-obstruction.md), and [Euler's paid Rule 90 spike](https://github.com/eliottcassidy2000/math/blob/9c65deccede9f62900aae8a086768e53257e3e2f/research/euler-gilbreath-spike-exact-retagging.md).

## First-loop identity

Start with distinct source names for the nonzero sites. Iterate D(g)(i)=|g(i+1)−g(i)|, inheriting the name of the larger parent when the output is nonzero. A loop at row t means that a comparison producing a row-t cell has two positive parents with the same name.

**The first loop is exactly two rows after the first strict interior peak** (an entry strictly greater than both neighbors), with infinity on both sides if there is no peak. This holds for finite shrinking intervals, bi-infinite rows, and cyclic rows of length at least three.

A peak makes two adjacent positive children with its name, so its grandchild is a loop. Conversely, until the first peak, each row has distinct names among its positive sites: a name occurs at one parent site, and it can win twice only if that site is strictly larger than both neighbors. The row containing the first peak thus still has distinct positive names, giving the lower bound on first loop. This tracks physical comparisons; a loop is an obstruction even if the two positive parent heights coincide.

The old seven-prime subinterval of the [nine unpaid extensions](./gilbreath-nine-unpaid-prime-steps-and-zsigmondy-innovation.md) has half-gaps (2,1,2,1,5,1). Its very first shared-line defect is at row 2, although the eventual winning route has nine free steps.

## Binary rigidity

On a bi-infinite row taking only 0 and H>0, scale by H. The update is adjacent XOR, the one-sided coordinates of Rule 90. The only rows with no winner loop at any depth are the two constants and the three translates of the periodic word 110. The same holds on a circle, with the nonconstant words possible only when the circumference is divisible by three.

A strict peak is now 010. If rows zero and one avoid 010 and the input is not constant, every run of zeros in the input must be a singleton. A transition at a longer zero run is isolated in row one: on the zero side the next XOR is zero, and on the one side it is zero since that one is not isolated in the input. Old zeros are separated by at least three, as distance two would give 010.

The second XOR row is x(i) XOR x(i+2). Each old zero at j therefore places ones at j−2 and j without cancellation. These two ones are not adjacent to each other. Each needs an adjacent contribution from the preceding or following zero to avoid being an isolated one. That happens exactly across an old zero gap of three. On the line any first or last zero leaves an isolated one. Thus if row two also avoids 010, all zero gaps are three and extend in both directions (or cyclically). Conversely the word 110 cycles among its translates under XOR, and a constant becomes zero.

Every other bi-infinite or cyclic binary row has a first loop by depth 4. This is sharp on the line for a single zero in a sea of ones. A single one attains depth 2 and a step boundary attains depth 3. For extra reproducibility one may enumerate cyclic words of lengths three through twelve, rejecting if either the original word, its first XOR, or its second XOR contains cyclic 010. The surviving words at length n number 2+3 times the indicator of 3 dividing n.

This is a zero-retag theorem, not a bound on the actual prime wall. The [two-source cyclic wheel fronts](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-WHEEL-FRONTS.md), [named observation-gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and [perfect-matching kernel](./matching-pooling-all-binary-collisions-and-extremal-fibers.md) are three other settings where one must keep the occurrences separate before identifying their labels.
