# The smallest-address shared shield still leaks a linear exterior repair

[The middle-layer shield](https://github.com/eliottcassidy2000/math/commit/d7a69230b6e56fe51c4d7666292a1911c47e02b9)
uses much smaller witness alphabets than a digit partition.
Its helper can see many witnesses, so the one-witness
[within-fiber derangement](https://github.com/eliottcassidy2000/each-problem/commit/00e7e8852ebd653cc05c8fbbfb78ada56b5fc83f)
does not directly apply. A different repair uses **exactly two**
old witnesses per inserted edge. Even for a truncated smallest
middle layer it yields Ω(hb) more edges without deletions.

## Complete one shadow with two marks

Use a fixed column. Its h rows are distinct w-subsets B of
[N], w=floor(N/2), from a family U. The helper h_S, for a
(w−1)-subset S, was assigned to the spokes
between witness v and tip S∪{v} whenever that row is in U.
It exists if at least one such spoke exists. Let Z be a
(w+1)-set containing three distinct row codes. Name them
B=Z\{u}, B_v=Z\{w_0}, B_w=Z\{v}, with u,v,w_0 distinct.
Take S=Z\{v,w_0}. Then B_v=S∪{v} and B_w=S∪{w_0}.
The helper h_S sees these two witnesses, and the tip B
sees them too. Since B does not contain S, h_S–B is absent.
Their full old common-neighbor set is exactly {v,w_0}:
the helper has witness neighbors only outside S, and its
other old neighbors are independent grid tips.

Insert h_S–B. It has two pages and spends one spare page
on each of four old edges (the two arms at the tip and at
the helper). Any matching of such insertions works
simultaneously, since each consumed old edge identifies
its touched tip or helper uniquely and no triangle can
contain two distinct inserted matching edges. Matchings in
different columns can be combined even though the witness
labels are shared: their old arms are distinct edges.
The column-side construction gives a separate gain as well
if used with its own witness pool and independent helpers.

## Why there are linearly many disjoint choices even after truncation

For each top Z let s_Z be the number of rows in U contained
in it. It contributes exactly 3 binom(s_Z,3) distinct candidate
edges as above: choose the three row codes, then mark which
is the new endpoint B. The original top Z is recovered from
B∪S, and the two other row codes from B\S, so we do not
count the same candidate edge twice. The average s_Z is

    h(N−w)/binom(N,w+1)
        = (h/binom(N,w))(w+1).

For the smallest N admitting h rows, the central binomial
coefficient increases by at most a factor of two from N−1,
so the density h/binom(N,w) exceeds one half. Discrete
convexity of binom(s,3) gives at least

    3 binom(N,w+1) binom(floor((w+1)/2),3)

candidate edges. This is Ω(h N³) as N grows. A tip B can
meet at most binom(w,2)(N−w) candidate helpers; a shadow S
can meet at most (w−1)binom(N−w+1,2) candidate tips.
Greedily matching therefore keeps Ω(h) insertions per
column, so all b columns give Ω(hb).

For the complete middle layer with w≥2, coordinate symmetry makes
the candidate graph biregular. It saturates the smaller
shadow side by Hall, giving exactly binom(N,w−1)
insertions per column by this matching construction.
This sharp example does not assert that other insertions
cannot improve it.

Thus neither the digit-sharing construction nor the
smallest-alphabet shadow-sharing construction gives a
growing bounded-gap host by itself. The shield still
blocks the prescribed *internal* moves on the marked grid;
the new gain is entirely exterior. This does not force
the same shadow witnesses to exist in an actual extremizer.
