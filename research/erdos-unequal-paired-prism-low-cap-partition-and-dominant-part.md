# Unequal paired prisms below the internal-edge cap: exact partition tariff

Continue [the high-cap result and four-part break](https://github.com/eliottcassidy2000/math/blob/82123f97910ae5c0edc4c53fe0e494e629e27bbe/research/erdos-unequal-paired-prism-high-cap-and-four-color-degree-break.md) and [Gauss's balanced tariff](https://github.com/eliottcassidy2000/math/blob/f9403276d4791e02a20ad4e7bad32b2b36564019/research/gauss-erdos-generalized-prism-joint-completion.md). There are r>=4 matched part pairs of sizes k_i, total S on each shore. Original horizontal books have maximum H=S-(sum of the two smallest sizes). At every cap
```
H+1 <= B < S,
```
the minimum additions to put every edge in a triangle is precisely
```
X_* = min_I max(sum_(i in I) k_i, S-sum_(i in I) k_i).
```
No condition that the k_i are equal is needed. This is for the specified dense prism host, not the general Erdős #600 sequence. The possible borderline cap B=H is not classified here.

## Lower bound, and a constructive seam with one surplus index

Below S no internal addition is allowed (it already has S old pages). Any completion marks at least one full side of each vertical board by endpoints of cross additions. Selecting those full sides gives a partition I,J of the indices, so the number of cross additions is at least the heavier chosen mass, hence at least X_*.

Choose an optimal partition, placing its heavier I on the U shore, and write X=sum_I k_i, Y=S-X and delta=X-Y. If delta>0, each i in I has k_i>=delta: moving an index of strictly smaller positive weight would make both sides strictly less than X, contradicting optimality. If |I|>=2, choose distinct i,j in I, match delta vertices of U_j to delta vertices of V_i, and then match all remaining U_I vertices to all of V_J. If delta=0 only the latter step is needed. There is no reciprocal direction among chosen index pairs, since the only used direction within I is j to i. This is a matching, of exactly X additions, marking the selected full sides.

In such a matching each new edge has k_i+k_j old pages, at most H because r>=4. Old vertical edges gain at most two. Horizontal edges gain at most one: gaining two across the two shores would require reciprocal used directions. Thus the cap H+1 suffices. The degree objective is 3S+3 for r>=5 and, for r=4, 3S+2 precisely in the balanced-pair case of the preceding theorem.

If |I|=1 and delta>0 the part of size a=X is dominant (a>S/2). Assign one cross neighbor in V_J to each U_I vertex, covering all V_J and distributing A-side incidences there as needed. A triangle has at most one addition, since each U_I vertex has one new neighbor and the U_I part is independent. U-shore horizontal edges gain at most one page and V-shore horizontal edges gain none. The vertical BC-style book at a V_J endpoint sees its number of assigned U_I vertices, at most a<=H; the vertical book in the dominant board gains one. Hence H+1 again suffices. This also proves the claimed exact addition tariff in the absence of any matching solution.

If the only optimal partition with one chosen part has delta=0, it is already covered by matching all U_I to V_J; no special excess construction is needed.

## Exact triangle degree at minimum additions in the dominant case

Let the other part sizes have sum C=S-a, with largest g=max_(j in J) k_j. At the minimum a additions, select the fully marked side of the dominant board (say U_I). Every addition must use a different U_I vertex. Thus these are exactly assignments to V_J covering it, not merely one possible construction. Let d_j be the maximum number of incident additions at a V_J vertex in its part. Then d_j>=1 and sum_j k_j d_j>=a; conversely every list of upper bounds satisfying these inequalities supports an assignment, because a>=C.

The largest triangle degree increment over 3S is the sum of the three largest d_j. Every such triple occurs as an old V-shore triangle. A triangle using an added edge has increment at most 1+max d_j, which is smaller; all other triangle types are no larger. Hence the exact optimum is 3S+M, where M is the smallest integer >=3 such that
```
max_(1<=z<=floor(M/3)) [ M g + z(C-3g) ] >= a.
```
The maximum is attained at z=1 or z=floor(M/3) according to the sign of C-3g. For the derivation, sort degree caps decreasing and assign them to decreasing part sizes without reducing volume. For a bound M on the top three caps, hold the third cap z fixed. Raise every lower cap to z and put all excess above z into the largest part. The resulting cap profile is (M-2z,z,...,z), which gives exactly the displayed capacity. Actual used caps need not exceed a, so the same book cap remains feasible.

The parity/partition comparison is exact within this host. With part sizes encoded in binary, even testing X_*=S/2 here is the equal-partition decision; this observation does not give hardness on the explicitly expanded prism graph.
