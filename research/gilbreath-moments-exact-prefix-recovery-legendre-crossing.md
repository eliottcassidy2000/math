# Every extra exact moment can replace one exact prefix cut

The [two-moment prefix repair](https://github.com/eliottcassidy2000/math/blob/6e7071e4471bc41782df268697d4ca5a4caed814/research/gilbreath-two-exact-moments-mixed-prefix-cut-budget.md) recovers a single missing exact cut. Here is the all-order recovery law, independent of the positions of the missing cuts or of any sign tape.

**Theorem.** Let x,y be sorted real lists of length n with equal total, and suppose their exact prefix sums agree except possibly at k indices. If their power sums agree through degree k+1, then x=y. Thus with r exact moments, any r−1 exact prefix cuts may be omitted, even nonadjacent cuts. This recovers the entire sorted offset list, not just the Gilbreath apex. The count is sharp over real lists in any open strict comparison chamber, for every fixed pattern of k omitted cuts, if only k moments are given.

## Proof by crossing count

Write A_i and B_i for the prefix sums, including A_0=B_0=0. The hinge sums have the envelopes
```
F_x(t)=Σ_j (t−x_j)_+ = max_i (it−A_i),
F_y(t)=Σ_j (t−y_j)_+ = max_i (it−B_i).
```
Let H=F_x−F_y. It is compactly supported because the lists have the same length and total. At a t where H>0, any maximizing x-line for the *combined* envelope has index i with A_i<B_i, since the y-line with the same slope lies below it. At a point with H<0, the winning index has A_i>B_i. Along an increasing sequence of t the active slopes of the combined convex envelope are nondecreasing. At a strict sign change of H the index must actually increase, because the inequalities at any one index cannot have both signs. So every alternating-sign sample consumes a different discrepant prefix index. There are at most k−1 sign changes.

Distributionally H''=Σ δ_(x_j)−Σ δ_(y_j). Two integrations by parts give
```
(j+1)(j+2) ∫ t^j H(t) dt = Σ x_i^(j+2) − Σ y_i^(j+2).
```
The moment hypothesis annihilates every polynomial of degree at most k−1 against H. If H were nonzero, put one simple real root at each of its sign changes (inside the zero interval if there is one); orient the resulting polynomial to make its product with H nonnegative and nonzero. This contradicts annihilation. Hence H=0, its second derivative recovers the multiset, and sorting recovers the list. With k=0 use the prefix differences directly.

## Real sharpness, even on a prescribed strict tape

Take a strictly increasing base list in the open chamber. Its k unfixed prefix coordinates are local coordinates on the fiber of all the other prefix reads. The derivative of power sum p_j in prefix coordinate i is
```
j (x_i^(j−1)−x_(i+1)^(j−1)).
```
For j=2,...,k this is −j(j−1) times the integral of t^(j−2) over [x_i,x_(i+1)]. The k−1 rows have full rank: any k−1 selected columns yield, after extracting constants, an integral of a strictly positive Vandermonde determinant over ordered, disjoint intervals of positive length. Thus the real constant-moment fiber for p_2,...,p_k locally has dimension one. The total, the pins corresponding to exact prefixes, and the strict comparison tape stay fixed. This is sharpness for **whole-list recovery** over the reals; it does not say every apex changes on every tape, does not establish an integer sharpness claim, and does not turn residue-only cuts into exact cuts.

The envelope also gives a necessary order pattern for any (k+1)-site ideal collision: if the first k power sums agree but the lists differ while only k prefix values may differ, all k prefix values must indeed differ and the signs of the prefix discrepancies must alternate. Otherwise H has fewer than k−1 sign changes and the same polynomial contradiction applies using moments through degree k.
