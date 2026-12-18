# Exact worst deadline-menu loss at fixed log span

The shared [log-gap concavity result](https://github.com/eliottcassidy2000/math/blob/930dd3cede44c40da6051419696f621c20e67fa5/research/littlewood-gilbreath-deadline-log-grid-sharp-capacity.md) establishes the sharp unrestricted 1/24 coefficient. Here we instead fix the span and evaluate the **exact worst full-menu loss**.

Let B>0 be the logarithmic span between the first and last positive masses, both retained. For a positive log gap h put `g(h)=(1−exp(−h)) exp(−h/(exp(h)−1))`, with g(0)=0. Assume only that gaps containing omitted masses have log length at most δ; unchanged gaps may be arbitrarily large. Write B=jδ+r, with j=floor(B/δ) and 0≤r<δ. The supremum over all finite banks and such coarsenings is
```
log[(1+B/e)/(1+j·g(δ)+g(r))].
```
It is approached by taking j full-width coarse gaps and one remainder and densely subdividing them. At fixed B the sharp leading coefficient is **B/[24(e+B)]** times δ². For equal coarse gaps δ=B/J the next error is O_B(δ⁴); with a general remainder the error is O_B(δ³).

## Proof

The [exact channel capacity](https://github.com/eliottcassidy2000/math/blob/f48106ec5861f9bed4f9d021f913ac087872061c/research/gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md) is the log of one plus the sum of positive-edge weights. Fine refinement of a positive gap h approaches weight h/e. Write R=(δ/e)/g(δ). Every allowed local fine/coarse ratio is at most R, including unchanged edges, and hence so is the ratio of total weights.

An unchanged gap h>δ contributes g(h) to both totals. Write h=kδ+v, 0≤v<δ. Replace it by k coarse gaps of δ and the remainder v, and take a fine-mesh limit on those pieces. The increases are ∆F=h/e−g(h) in fine weight and ∆C=k g(δ)+g(v)−g(h)≥0 in coarse weight (concavity, g(0)=0). They obey
```
∆F−R∆C = v/e−R·g(v)+(R−1)g(h) ≥ 0,
```
since v/e≥g(v) and g(h)≥g(v). The total ratio cannot decrease. Newly subdivided gaps have ratios at most R, so the argument iterates and eliminates every unchanged long gap.

Once all coarse gaps are at most δ, the fine total is at most 1+B/e. The coarse total is minimized by stacking δ gaps and one remainder: for two gaps strictly between 0 and δ, move mass from the smaller into the larger until one hits 0 or δ, which by concavity never increases their sum. This yields the formula. Expanding g(h)=h/e−h³/(24e)+O(h⁵) gives the coefficient above. The initial edge of weight one is what dilutes the local loss at fixed span.

For B=log 2, the leading coefficient is 0.008466, versus 0.041667 for the unrestricted local envelope. This concerns *optimized capacity*, not the [loss for every fixed prior](https://github.com/eliottcassidy2000/math/blob/9f14828c8d9c7a12fed66799c533db8b00f15ff9/research/gilbreath-deadline-fixed-prior-compression-exact-minimax.md) or the actual prime-gap law.
