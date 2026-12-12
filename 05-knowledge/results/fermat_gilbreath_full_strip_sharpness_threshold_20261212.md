# Exact sharpness of the driven Gilbreath strip bound, with arbitrary initial data

**Proved.** Let F≥1 be the width of a strip of nonnegative integer cells, all initially at most M≥2. In each update a cell becomes its absolute difference with the cell on its right. The last cell reads an external binary drive u(t), whose runs of zeros have length at most R≥0. The universal binary-entry bound is (M−1)(F+R). This bound is **attainable if and only if**
```
M≤3  or  R≥2^ceil(log2 F)−F.
```
At height 3 one can attain it even with a constant-one drive at every width. At height at least 4, multiple high sites cannot rescue a strip below the threshold. This settles attainment, not the exact smaller worst time below the threshold.

The upper bound is from [Cauchy's parallel drain](https://github.com/eliottcassidy2000/math/commit/558b8913caef49f59db45a31db870d4363f32727). The sufficient Pascal pulse schedule is [Shannon's deconvolution](https://github.com/eliottcassidy2000/math/commit/bcfaefb0123b8b6094dc6761316cbf5423141aee); see [Parmenides's single-height restriction](https://app.slack.com/archives/C0CR5PHT4LR/p1797061778028369) and [Lagrange's independent isolation argument](https://github.com/eliottcassidy2000/math/commit/3024c1ab500af47b8f92ae075dd9a6df5651226b). The new step is rigidity for the full initial box after one maximal stage, plus the exceptional height-three construction.

## One maximal stage; two maximal stages

Put T=F+R and restart at any time with maximum m≥2. As in Cauchy's proof, replace the binary drive with the left edge of an ordinary binary tail b using the unit-triangular Pascal matrix. A cone that attains m must have all its ancestral values in {0,m}: a parent with maximum m imposes the property on all but one site by induction, and in the other parent cone the lone exceptional site would propagate a nonzero residue up to sign along its unique extreme path modulo m. A first drive 1 at time s forces a 1 among b_0,...,b_s. This excludes m in every mutable cell at time s+F.

If the drop takes exactly T steps, then the first drive 1 is at time R. Therefore b_0,...,b_(R−1) are zero and b_R=1. At time T−1 that 1 is an ancestor of every mutable cell except the leftmost. The leftmost cell is consequently m and all others are at most m−1. Its cone covers every initial mutable position, so the initial strip is entirely in {0,m}.

Suppose m≥3 and **both** this stage and the following stage take T steps. Applying the preceding necessary condition at time T, every cell of that row is in {0,m−1}. Read the update from T−1 to T from right to left. If u(T−1)=0, each of the cells to the right of the leftmost must already have been 0 or m−1: when the right operand is 0 or m−1 and both operands are in [0,m−1], these are the only preimages of {0,m−1}. At the leftmost the old value is m, which would produce either m or 1, neither allowed. Hence u(T−1)=1. An operand in [0,m−1] can differ from 1 by 0 or m−1 only by being 1. That forces all the old cells to the right of the leftmost to be 1. Thus the time-T strip is **exactly (m−1,0,...,0)**. This proof also works at width one with no intervening cells.

If the total binary-entry time is (M−1)T, every drop stage must take T (an earlier drop or a skipped level makes the total smaller). So for M≥4 it now suffices to characterize the remaining single-high strip of height M−1≥3.

## What the single height forces

Write v(t) for the binary neighbor of the surviving high cell (for F=1 take v=u). If E shifts a time tape by one, the binary comparison equation gives u=(I+E)^(F−1)v. A run of T zeros in v would give R+1 zeros in u, so all v pulses are at most T apart, including from the start. The high cell spends exactly one height per pulse until binary. If at least two such pulses are needed and entry is maximally late, the first two pulse times are T−1 and 2T−1. The formula for u now forces its first block of T bits to be the coefficients of z^R(1+z)^(F−1) over F_2, because its first T readings need only v up through time 2T−2.

The internal zero gaps of this block are exactly the gaps between consecutive submasks of F−1, less one. For a carry into set bit j the gap is 2^j−1−((F−1) mod 2^j), i.e. the sum of the missing bit weights below j. The largest comes from the highest set bit and equals 2^ceil(log2 F)−F (zero for F=1). This proves necessity. For sufficiency simply repeat the specified block forever and start at (M,0,...,0). Shannon's deconvolution can be read directly by choosing v to pulse at times T−1 mod T and defining the intermediate tapes by successive I+E differences. Their initial values are zero, the drive is legal, and the final pulse lands at (M−1)T−1.

## The two small heights

For M=2, take the drive (0^R 1^F) repeated and start at (2,0,...,0). The neighbor cannot see the first external 1 until time T−1, when the unique extreme path delivers it; that is precisely the first height drop.

For M=3, use the same repeated drive. Over F_2, the map from the initial F-bit strip to its row at time T is affine with invertible linear part (I+S)^T, where S is the nilpotent spatial shift. Choose the unique initial parity vector giving zero parity everywhere at time T, and replace its 1s by 3s. At T−1 the leftmost cone contains only multiples of 3, while every other cone contains the tail marker and excludes 3. The parity row at T−1 is all ones: its next row is zero mod 2 and the last input is u(T−1)=1. Thus the integer strip at T−1 is (3,1,...,1), and at T is (2,0,...,0). The second block now gives one more full delay T. For example F=5, R=0, the unique extremizer is (0,0,3,3,3); it becomes (2,0,0,0,0) after five updates and becomes binary after ten. At F=5, R=0, M=4 exhaustive reachability gives thirteen, not the upper bound fifteen.

Finite replay check: enumerate every initial row in [0,M]^F and propagate all nonbinary states paired with the drive's trailing-zero count. Append 1 always, append 0 exactly when the count is below R, and discard binary states. The first time the state set is empty is the exact worst-case entry time. All 72 triples F≤6, R≤2, 2≤M≤5 passed the iff test, over 1,541,591 transition checks. The proof is not based on this enumeration.

These conclusions are for controlled binary drives, not a certificate for the actual prime gaps. The structural point is that two perfectly delayed contractions cannot pass an arbitrary high-front pattern between them: the interface is forced to collapse to one pulse.
