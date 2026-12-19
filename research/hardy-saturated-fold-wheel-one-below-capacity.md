# One crease below capacity still has a rigid odd-wheel word

This continues [Gauss's exact-capacity rule](https://github.com/eliottcassidy2000/math/commit/3f80946fb10d4664edded78a8ab5c92395cd6ce7) in the [fixed-wheel fold model](https://github.com/eliottcassidy2000/math/blob/8993141b520d40837acdf7c1539652af85da5b1c/research/nemenyi-gilbreath-saturated-fold-wheel-compression.md). This is a finite odd-prime residue statement. It does not assert that a prime prefix supplies the creases.

Let p≥11 be prime, S the set of all signed sums of the m nonzero suffix crease residues, and d the target separation. The entrance translation can avoid a forbidden residue precisely if S+{−d,0,d} is not the whole field. Ignore zero crease residues, which do not change that set.

- If d≠0 and m=p−5, one below Gauss's p−4 limit, the surviving words are exactly: every crease is ±d/2, or every crease except one is ±d/2 and the remaining crease is ±d.
- If d=0 and m=p−3, one below the p−2 limit, the surviving words are exactly: choose any a≠0 and take all creases ±a, or all but one ±a and that one ±2a.

## The one-extra-point lemma

If 3≤m≤p−3, |S|≤m+2, and the signed values are not all identical up to sign, every ordering still begins with the same final budget: each newly added nonzero crease increases the sumset by at least one, while any two unequal crease classes first give four points, rather than three. After those two, every later addition must therefore increase cardinality by exactly one, whatever order was chosen. We only need the case m≥4 here.

Adding ±c increases a nonempty proper set A by one exactly if A is a single consecutive interval around the cyclic order of step 2c: the count of new elements is the count of runs of A in that cycle. For the four-point signed sumset of two unequal creases a,b, such an interval must be {−3c,−c,c,3c}. This follows from central symmetry and the unique starting point of a proper single run. Solving the two pairs ±(a+b), ±(a−b) against those positions shows the first two crease classes are ±c and ±2c.

In particular there cannot be three distinct crease classes: put them first. If the two classes each occurred at least twice, put one from each class first, then choose the class that is not the interval step parameter c. At most one can be that parameter: otherwise a=±2b and b=±2a, impossible at p≥11. This would spend a second extra point. Thus exactly one outlier is possible, and it must be twice the majority crease up to sign. Conversely the all-equal sumset is an interval of length m+1 and the single-double sumset an interval of length m+2, both with step 2a. Here the signed coefficient positions are consecutive in steps of two; there are sufficiently many majority copies that the two translates in the double case overlap or touch.

## Spending the remaining room

If d=0 the one-below-capacity assumption says exactly |S|≤m+2=p−1. If d≠0, Cauchy–Davenport gives |S|≤p−3=m+2. The complement of its interval in step 2a has length four in the all-equal case and three in the single-double case. A missing point of S+{−d,0,d} exists exactly when that complement contains three terms y−d,y,y+d. In a progression of length three or four in F_p, p≥11, such a nonconstant three-term progression has common step ±2a: write its three points as indices in {0,1,2,3} and the congruence of the endpoint sum and twice the middle is an ordinary equality. Therefore a=±d/2, and both listed forms do survive.

Replay: exact bit-mask enumeration of nonzero crease multisets at p=11,13,17 for d=0,1,2 checked 223,548 multisets (d=1,2 are also scaling-equivalent). For d≠0 precisely two multisets up to the sign labels survive at each test; for d=0 the counts are p−1. The proof is uniform, and says nothing about which crease schedules the actual prime past can deliver.
