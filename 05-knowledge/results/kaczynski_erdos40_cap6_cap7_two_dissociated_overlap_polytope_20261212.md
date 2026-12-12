# The exact cap-six and cap-seven overlap polytope on 2-dissociated shifts

2026-12-12. Following [Euler's dissociated cap-four and cap-five region](https://app.slack.com/archives/C0CR5PHT4LR/p1797040017188979).
Let the distinct positive shifts \(t_1,\ldots,t_m\) be **2-dissociated**:
\(\sum c_i t_i=0\), \(c_i\in\{-2,-1,0,1,2\}\), implies \(c=0\).
This includes any selection of distinct powers of 3. For a set with cap
\(R=6\) or 7 on ordered sum representations, the exact region of
simultaneous limiting overlaps is
\[
 x_i\ge0,\qquad \sum_i x_i+\tfrac12\max_i x_i\le1.
\]
Every vector in it is attained along all prefixes of a single infinite
set of cap at most 6. The common retention optimum is \(2/(2m+1)\).
This is an overlap result, not an assertion about dense bases.

## Necessity

The [rooted local-limit theorem](kaczynski_erdos40_rooted_tile_limit_complete_classification_20261212.md)
reduces to finite tiles of internal ordered cap at most 3.
Inside such a tile a positive distance \(t\) appears at most twice:
two distinct pairs \((a,a+t),(b,b+t)\) would give
\(a+(b+t)=(a+t)+b\), hence four ordered representations unless
\(a+t=b\) or \(b+t=a\). Thus if both occur they are adjacent
segments of a three-term progression; three occurrences are impossible.

Connect the tile by the selected shifts, with edge labels \(i\).
A simple cycle would give a relation among the \(t_i\) with coefficients
in \([-2,2]\). If they are all zero, every used label occurs twice
with opposite traversal signs. But in the ambient graph the two
edges of that label meet, and in a simple cycle they must be
traversed consecutively in the same sign, because they are adjacent
segments of a progression. Contradiction. Thus each connected
component is a tree. If it has \(a_i\) edges of label \(i\), then
\(a_i\in\{0,1,2\}\), and its overlap vector is
\(a_i/(1+\sum a_j)\). Its coordinates satisfy the stated inequalities,
which are convex. The original vector is a point-weighted mixture
of such vectors.

## Sufficiency and simultaneous compatibility

For any \(a\in\{0,1,2\}^m\), take the increasing path of prefix sums of
the word with \(a_i\) copies of label \(i\), in one common label order.
Equality of distances between any two intervals, including intervals
of different words, forces equality of every label multiplicity in
those intervals, by 2-dissociation.

Within one word a distance between distinct vertices can repeat
only for the two single-step segments of a repeated label: an
interval containing two distinct labels is uniquely placed by its
endpoint label counts and the order. The repeated segments are an
adjacent progression pair. Two distinct unordered representations of
a sum either produce a duplicated distance from four distinct
vertices, which is impossible, or they use a diagonal and contribute
exactly three ordered representations. A third unordered
representation would give two non-diagonals, impossible. Thus the
internal cap is 3. A measured shift cannot arise from a multi-step
interval, again by 2-dissociation, so the profile is the desired one.

Between two words, four equal cross-sum representations would give
four strictly increasing points in the first and four strictly
decreasing points in the second. The three consecutive subintervals on
the first path would have the same multiplicity vectors as those on
the second path read backwards. In the first path their label
supports are increasing in the common order; in the reversed
path they are decreasing. Hence all three intervals would have
to use the same label. No label has three copies. Thus every pair
of such words has cross-sum peak at most 3, and the whole finite
bank is simultaneously compatible at cap 6.

Finally take \(S=\sum_i x_i\). In the displayed region \(S<1\) and
\(y_i=x_i/(1-S)\in[0,2]\). Independently choose \(a_i=2\) with
probability \(y_i/2\) and 0 otherwise. Weight each vector
\(a/(1+\sum a_j)\) by its selection probability times
\((1-S)(1+\sum a_j)\). The weights sum to one and their mean vector
is \(x\). The compatible finite-bank construction realizes them
by point-weighted tile frequencies in one infinite set.
