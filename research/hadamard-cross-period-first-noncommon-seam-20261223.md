# Cross-period first noncommon seam (pass 121)

Directory 000060; operational technology excluded. Independent extension of [periodic repair balls](https://github.com/eliottcassidy2000/math/commit/e348a370c93f969e4438536bca4bb8e537ca0c0d). Two different prime periods may share a common refinement. We now measure the exact first cost that forces a genuinely different seam, rather than recovering a common periodic word.

Let length q be divisible by distinct odd primes p<r. C_p,C_r are words invariant under cyclic subgroups of orders p,r; C_p∩C_r=C_pr. Alphabet size a>=2. Put h=q/(pr).

**Theorem.** For X in C_p\C_pr and Y in C_r\C_pr, minimum Hamming distance is p+r-2. Exactly q*a^h*(a-1) ordered pairs attain it. Ball intersections of radius t with 2t<p+r-2 between C_p and C_r are entirely explained by C_pr: a word within t of each is already within t of C_pr. At t=(p+r-2)/2 there exist genuinely new midpoints.

Each pr-block is a p-by-r board. X depends only on the column, Y only on the row. If one label list is nonconstant while other is constant, their disagreement is at least p (X nonconstant) or r (Y nonconstant). If they are nonconstant on different boards, total≥p+r. If both nonconstant on one board, maximize agreements sum_l n_l m_l over two positive-composition histograms, neither supported at one label. The maxima occur at extreme points (r−1,1),(p−1,1), by convexity separately; pairing biggest counts maximizes the dot product and gives (r−1)(p−1)+1. Both sizes are odd and >=3, and distinct, so equality requires these two histograms, with same majority and same minority, uniquely up to color naming. Hence minimum disagreements p+r−2. To attain equality both are nonconstant on exactly that board; all other boards agree in a constant. Count h choices of board, pr choices of one exceptional row/column, a(a−1) choices majority/minority, a^(h−1) background choices =q a^h(a−1).

At t<(p+r−2)/2, choose X,Y nearest to the observed word; if neither belongs to the intersection triangle inequality contradicts the bound. At equality use minimal pair and choose a Hamming midpoint, taking a or b outlier symbols on discordant sites. Let s=(r−p)/2, u number of selected X-outlier sites outside the common outlier cell, v number of selected Y-outlier sites; midpoint requires v=u+s. The total outlier count is 1+2u+s. Since p>=3,r>=5, this never exceeds pr/2. Therefore the midpoint is outside the ball of radius t around C_pr exactly when u>=(p−1)/2. Number of such midpoint incidences per pair is

    sum_{u=(p−1)/2}^{p−1} binom(p−1,u) binom(r−1,u+s).

It is positive (take u=p−1) and exactly counts pair-marked midpoints, not necessarily distinct observed words across pairs. Examples (p,r : t, outside midpoint incidences per pair): 3,5 : 3,16 out of 20; 3,7 : 4,55 out of 70; 5,7 : 5,186 out of 252. Thus the first truly shared ambiguity in a 15-clock is three edits, unlike the first within-period two-edit overlap.

For subgroup orders d,e with gcd g and incomparable reduced coprime sizes p'=d/g,r'=e/g, the same board argument after collapsing the common g-cycles multiplies the distance by g. This applies to arbitrary odd reduced sizes >=3, not just prime orders; number of extremal ordered center pairs is (q/g)*a^(q/lcm(d,e))*(a−1).

## Atlas roots
- [Affine ratio intersection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-ratio-intersection-cyclic-module-period.md), genuine full-period kernel rather than common scalar.
- [BSD synthetic confluent sections](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-synthetic-intersections-confluent-gluing-and-jet-support.md), common section versus extra marked jet.
- [Cyclic chord intersection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-boundary-cover-chord-intersection-steiner.md), overlapping intervals do not imply a new component.
The cross-board extreme is the discrepancy analogue of Shannon's relational second moments: two-level histograms are sufficient for this extremum, while genuinely different marked sites keep the new seam. This is a finite periodic-word geometry theorem only.
