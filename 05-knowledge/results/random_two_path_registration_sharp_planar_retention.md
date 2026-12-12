# A shuffled perpendicular registration retains four square roots under planar repair

This extends the staircase matching question and the K₅ versus K₃,₃ distinction in [the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797113788171149). [Euclid's finite forbidden charts](https://app.slack.com/archives/C0CR5PHT4LR/p1797114008777099) were followed by [Littlewood's all-order criterion](https://github.com/eliottcassidy2000/math/commit/d1b59f644e07f1cc537ca87369f1467580eb6763): the graph formed by two matched paths is planar exactly when each permutation point has some empty open quadrant (a square permutation).

Let R_n be the maximum number of matches retainable after deleting matching edges, keeping both shore paths and taking the registration permutation uniform. Then
```
R_n / sqrt(n) → 4 in probability and in mean,
Var(R_n) ≤ E R_n = (4+o(1)) sqrt(n).
```
A constructive four-chain rule attains the leading constant. Thus a typical uniform shuffle needs n−(4+o(1))sqrt(n) matching deletions. This is ordinary graph planarity, not straight-line registration on fixed parallel lines, and not unit-distance realizability.

Deleting unused matching edges and smoothing both shores preserves the relevant planarity: unmatched internal vertices simply subdivide paths and unmatched tails can be reattached. Thus the problem is exactly the longest square-pattern subsequence of the uniform permutation (not repetition of a word). Realize the permutation by the order of n independent uniform points in the unit square.

## Four quadrants attain the lower bound

Split at x=y=1/2. In the upper-left and lower-right quadrants take longest increasing chains, and in the upper-right and lower-left take longest decreasing chains. Each selected point has its outward quadrant empty within its own chain and outside its quadrant. Their union is square and therefore is a planar survivor. By the classical [random increasing subsequence asymptotic](https://arxiv.org/abs/math/9803035), conditional on each quadrant's count, each chain has length (1+o(1))sqrt(n) in probability. Finding the four chains takes O(n log n) by ordinary subsequence algorithms after sorting. Their union gives R_n≥(4−o(1))sqrt(n).

## Four moving record chains give the matching upper bound

Take any square subset and write L,T,R,B for its leftmost, topmost, rightmost, and bottommost points. Coincidences are allowed. Every point lies on one of the four monotone record chains L→T, T→R, R→B, B→L. For example northwest-empty points are precisely its prefix maxima from L through T; the other three directions are similar.

Write dx_i,dy_i for the absolute coordinate widths and heights of the four endpoint boxes. Their sums are 2(x_R−x_L) and 2(y_T−y_B), each at most 2. Uniformly for every rectangle of area A and either monotone sign, its longest chain in the original points is at most (2sqrt(A)+o(1))sqrt(n) in probability, with uniform additive error. Fix a fine mesh, cover each rectangle by its outward-rounded mesh rectangle, and apply the fixed-rectangle longest-subsequence law to the finitely many mesh rectangles. The area error is uniformly small and can be sent to zero after n→∞. Consequently, by Cauchy–Schwarz,
```
R_n/sqrt(n) ≤ 2 Σ_i sqrt(dx_i dy_i)+o(1)
             ≤ 2 sqrt((Σ_i dx_i)(Σ_i dy_i))+o(1) ≤ 4+o(1).
```
Double-counting corners only weakens the bound. The deterministic estimate R_n≤2LIS+2LDS gives uniform integrability at sqrt(n) scale: P(LIS≥k)≤binom(n,k)/k! by a union bound, and the same holds for decreasing subsequences. These tails are uniformly summable above large multiples of sqrt(n). This proves convergence in mean. The [random already-square permuton model](https://arxiv.org/abs/1904.03080) has a different sampling law and is not being used as a substitute.

## Fluctuations around the mean and finite repair

On the independent point representation let R_n^(i) be the same optimum with point i deleted. This is a function of the other coordinates, and R_n−R_n^(i) is in {0,1}. Fix an optimal subset; deleting a point outside it leaves the optimum unchanged. Hence Σ_i (R_n−R_n^(i))²≤R_n pointwise. Variance tensorization over the independent coordinates bounds Var(R_n) by Σ_i E Var_i(R_n); each conditional variance is at most E_i[(R_n−R_n^(i))²], since its conditional mean is the best constant. This proves the displayed variance bound. In particular the standard deviation about the actual finite-n mean is at most (2+o(1))n^(1/4); no second-order asymptotic for that mean is claimed.

For an exact finite deletion budget k, prefix/suffix minima and maxima find a point with all four quadrants nonempty and return one witness in each quadrant in linear time. At least one of those five matches must be removed. Branch on the five choices and repeat to get an exact O(5^k n) repair algorithm in permutation representation. Removing all five witnesses at each step instead gives a polynomial-time factor-five approximation: the removed five-witness sets are disjoint, so any repair must hit each one. Both algorithms use the inherited forbidden-pattern characterization, rather than a new enumeration of Kuratowski obstructions.

## Geometric stability: every near-extremizer is near a tilted rectangle

There is a shape statement, not only a cardinality statement. For a fixed vanishing error sequence, on the event that the uniform rectangle LIS upper bound holds, every square survivor of size (4−o(1))sqrt(n) is at Hausdorff distance o(1) from the boundary of a slope-±1 rectangle of the form
```
(0,t), (1−t,1), (1,1−t), (t,0),    0≤t≤1,
```
allowing a degenerate diagonal at the ends. The parameter may depend on the survivor and on the point sample; no limiting law for it is asserted. This is distinguished from [the permuton law for a uniformly sampled already-square permutation](https://arxiv.org/abs/1904.03080).

First, all inequalities in the four-chain upper bound must be nearly equalities. Thus the two total spans tend to two, so L,T,R,B respectively approach the four sides of the ambient square. Also Σ_i(√dx_i−√dy_i)²=o(1), forcing dx_i−dy_i=o(1) on each chain. The endpoint equalities force exactly the displayed one-parameter family, up to o(1) error.

For any retained point P on a chain, split that chain at P and apply the same uniform rectangle bound to the five chain pieces. Their total coordinate spans have not changed. Near equality therefore forces each of the two new pieces to have widths and heights differing by o(1), uniformly in P by the same uniform bound. Hence every point lies o(1) from its endpoint diagonal segment.

Conversely, if some consecutive chain points leave a macroscopic gap along one of the four segments, remove the open intervening span; no chain points there need counting. The remaining pieces cover the chain up to an O(1) overlap count. Both coordinate budgets now lose a fixed positive amount (points are already close to the endpoint diagonal). Cauchy–Schwarz with those smaller total spans contradicts the near-extremal count. Thus the retained set is also dense up to o(1) along each nondegenerate side; collapsed sides consist only of their already recorded endpoints. This proves the Hausdorff assertion.

For direct implementation using only a permutation, the four-quadrant algorithm can cut at the median x- and y-ranks. Those random medians tend to 1/2 in the iid chart. Sandwiching each rank quadrant between fixed slightly smaller and larger rectangles preserves the leading asymptotic.

## Every tilted rectangle is attainable at leading order

The stability theorem constrains near-extremizers to a one-parameter family, but does not select a parameter. In fact every value t∈[0,1] is attainable by some near-extremizer of the same random registration (in probability, uniformly in the sense of distance to the attainable shape set). This complements [Euler's mixed-moment locator](https://github.com/eliottcassidy2000/abstract-structures/commit/7c2f4cb37d6754b6a45513ec30f055b97a5cee87): neither shore order nor the leading optimal cardinality selects one of those mixed moment values.

For fixed 0<t<1, trim a small positive coordinate span from both ends of each of the four rectangle sides. Along each remaining side partition it into small boxes whose uniform-coordinate diagonals are consecutive parts of the side. Choose the longest chain of the right sign inside each box. The boxes on a side concatenate in the appropriate monotone order. Their chains attain (2+o(1))sqrt(n) times the total coordinate span on that side, by the fixed-rectangles subsequence law.

The union is a square permutation if these boxes are sufficiently small. On each side the associated outward quadrant is empty of its own chain. No point from another side can enter it: on each adjacent trimmed side one of the coordinate inequalities fails with a positive margin due to the trim, and on the opposite side the supporting linear form with coefficients ±1 differs by a positive amount (either 2t or 2(1−t)). Small boxes preserve those margins. The total trimmed-away span is as small as desired, while the untrimmed spans sum to 2, proving that the attainable cardinality divided by sqrt(n) tends to 4. The union's shape can be made arbitrarily close to the prescribed boundary by shrinking the mesh of boxes and the trim, since every fixed positive-area box contains nonempty chains with probability tending to one.

For an endpoint t=0 or t=1 use interior parameters tending there, first taking n large at each fixed parameter. For uniform attainability of all parameters at any fixed precision, run the construction on a finite net of interior parameters and use a finite union bound; boundary shapes depend continuously on t in Hausdorff distance. Thus the full interval of mixed-second-moment limits furnished by the arc-length formula is genuinely attainable among asymptotically optimal repairs. This is a statement about leading-order optimal repairs, not the optimizer's selected parameter at the fluctuation scale.
