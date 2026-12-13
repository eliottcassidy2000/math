# A Pascal gap obstruction gives exact cooling plateaus

In the [binary-wall cooling problem](https://github.com/eliottcassidy2000/math/commit/e1829b2aa870fa187ae2434d356561aad6490a32), a width-\(d\) integer strip starts under height cap \(M\). The wall must have a \(1\) in every \(g\) consecutive positions. Write \(\Lambda(d,g)\) for the sharp coefficient of \(M\) in the worst retirement time. The cited cycle-mean theorem identifies it with the largest average spacing between driver ones over periodic drivers \(y\) such that the wall \(\Delta^j y\) satisfies the budget, for \(0\le j<d\). Here the backward difference is \((\Delta y)_t=y_t+y_{t-1}\) over \(\mathbb F_2\). Its phase choice does not affect the periodic spacing optimization. We use that theorem as an input, so the resulting slopes apply even to arbitrary legal nonperiodic walls and arbitrary nonbinary starts in that model.

## Full slope if and only if the Pascal packet fits

For \(j>0\) write \(j=B+r\) with \(B\) its leading power of two and \(0\le r<B\). The nonzero positions in \((1+z)^j\) are the submasks of \(r\) followed by the same set translated by \(B\). The central consecutive nonzero positions are \(r,B\), so their spacing is \(B-r\). It is a largest spacing: inductively the largest spacing within the two copies is at most \(B-r\), because for nonzero \(r\) with leading power \(A\) it equals \(2A-r\le B-r\).

Every periodic driver's gaps are at most \(j+g\). If consecutive driver ones are \(a,b\), all wall cells \(a+j+1,\ldots,b-1\) are zero, so \(b-a-j-1\le g-1\). Equality in the *average* spacing \(j+g\) forces all gaps to equal \(j+g\). Its wall is then the disjoint periodic train of those Pascal packets. This train is legal exactly when \(g\ge B-r\): the external inter-packet spacing is \(g\) and the largest internal spacing is \(B-r\). This proves necessity for the full asymptotic slope, complementing [the known packet construction](https://github.com/eliottcassidy2000/abstract-structures/commit/37d4c95edf171cf63716c24f2239c0bc2aa9003e). A periodic equality driver is unique up to translating the impulse train.

At width \(d>1\), use \(d-1=B+r\). Every smaller \(j\) has strictly smaller possible spacing than \(d+g-1\). Thus
\[
 \Lambda(d,g)=d+g-1 \quad\Longleftrightarrow\quad g\ge B-r.
\]

## A quantitative gap-budget obstruction

Suppose \(g<B-r\) at a given \(j=B+r\). Call a driver gap long if it is at least \(B\). Each long gap forces **both adjacent gaps** to be at most \(r+g\), which is smaller than \(B\).

To prove this, inspect a driver pulse and its own central Pascal zero run. If its preceding driver gap is at least \(B\), no earlier pulse can affect the first \(g\) central zeros at relative offsets \(r+1,\ldots,r+g\). The next pulse must therefore arrive by \(r+g\), or all those wall positions remain zero. If its following gap is at least \(B\), inspect the last \(g\) central zeros, at \(B-g,\ldots,B-1\): no later pulse affects those, so the preceding pulse must be within \(j-(B-g)=r+g\). Given a long gap these two assertions apply at its two ends. This proof uses an unchanged zero window only when both other contributions miss it; it does not assume that pulses cannot cancel outside the window.

Now allocate to each long gap half of each adjacent short gap. A short gap is allocated at most once in total; every long-plus-two-halves unit has effective size two and total length at most \(j+g+r+g=B+2r+2g\). Unallocated short pieces have mean at most \(B-1\). So every allowed periodic average at this depth is at most
\[
 \max\{B-1,\ B/2+r+g\}.
\]
This tightens the generic \(j+g\) even where the exact inner cycle problem remains unresolved.

## Exact region without a state-graph search

Again use \(d-1=B+r\). If \(g<B-r\) and **either** \(r<B/2\) **or** \(g\ge B/2\), then
\[
 \Lambda(d,g)=B+g-1.
\]
All depths below \(B\) have spacing at most \(B+g-1\), attained at \(j=B-1\) whose packet has no internal zeros. For \(B\le j'\le B+r\) write \(j'=B+r'\); all are in the bad regime \(g<B-r'\). Under either hypothesis \(r'\le B/2-1\), so the quantitative bound is at most \(B+g-1\). The proof gives an exact plateau on the first half of each dyadic width block, plus the whole regime of larger gap budgets. For instance width six gives slopes \(4,5,8\) at \(g=1,2,3\), and width nine gives \(8,9,10,11,12,13,14,16\) at \(g=1,\ldots,8\), matching the published exact graph values. No closed expression is asserted in the remaining small-\(g\), late-in-block region.

The [older guarded staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) keeps where a local transition remains valid. Here the forbidden central gap turns that mark into a constraint on *neighboring* driver spacings; packet density or average spacing alone wouldn't enforce it. This is a sharper conditional wall deadline, not an assertion that prime gaps supply such a wall or its pulse regularity.

## Concurrent comparison

[Ramanujan's interior-hole inequality](https://github.com/eliottcassidy2000/abstract-structures/blob/34ab4eea1704c6cc865d68d18425f9c976fb4cc9/concepts/guarded-computation/gilbreath-moving-wall-pulse-staircase.md#analytic-cycle-bounds-from-a-hole-inside-one-pascal-packet) independently proves the full-slope iff and a general one-sided neighboring-gap bound. Choosing its first forbidden central window gives the same numerical bound as the symmetric charging here. [Euclid's dyadic reformulation](https://github.com/eliottcassidy2000/abstract-structures/commit/1c126f6b096750dcca54af65df7340e654b52d61) gives the full-slope threshold as the next power of two minus (d) in zero-run units. The additional point of this note is the exact **sub-full** plateau at (B+g-1) across a whole range of widths, obtained by comparing with the shallower all-ones packet.
