# The cheapest full-rank single sign has quadratic weak peak

For dyadic P≥8, prescribe exactly one strict right-minus-left reversal and allow ties at every other comparison. Among all single-sign placements whose frozen mod-eight response has full rank P−3, the **exact least positive integer source peak** is
```
1 + C(P−4,2) + 3(P−5) = 1 + (P−5)(P+2)/2.
```
It is attained at the **right boundary** (h,j)=(P−4,3), in the orientation with right-minus-left nonnegative away from that comparison. The least peak for the left-boundary placement alone is the [quartic](https://github.com/eliottcassidy2000/math/blob/6361c05be7c113a40928f7f529b13dbfab197796/research/ramanujan-gilbreath-boundary-sign-sharp-height-law.md) 1+C(P−2,4)+C(P−2,2). Reflection preserves the frozen ranks, but it reverses the usual comparison orientation, so these physical costs need not agree. The new peaks at P=8,16,32,64 are 16,100,460,1948.

## A general obstruction to a long initial zero run

Write h=P−k for the marked row, j∈{0,…,k−1} for the sign's position, and z for the row at depth h−1, of length k+1. The row y at depth h has length k, with y_j≥1. Since all later differences have the positive weak orientation, Newton's expansion gives y_i=Σ_s t_s C(i,s) with nonnegative integer t_s. Inverting across the single reversal with anchor b=z_(j+1) gives
```
b = z_0 + Σ_(i<j)y_i − y_j.
```
Put f=floor((j+1)/2). If z_0,…,z_f were zero then y_0,…,y_(f−1)=0, so t_s=0 for s<f. But in the displayed formula the coefficient of t_s in y_j−Σ_(i<j)y_i is C(j,s)−C(j,s+1), strictly positive for f≤s≤j. At least one such coefficient participates because y_j≥1. This would force b<0. Thus z has a positive coordinate at index ≤f.

Below z every comparison has the positive orientation. Repeated inverse prefix sums propagate a unit at index i of z into the last source with weight C(P−2−i,k−i), in addition to the positive initial source constant. Hence peak ≥1+C(P−2−floor(k/2),ceil(k/2)). This uses f≤floor(k/2), and these weights fall with i.

## Which rank-admissible placement wins

By the [single-sign exclusions](https://github.com/eliottcassidy2000/math/blob/b147535abec22462daf8a9d9764228c21a3bdedc/research/littlewood-gilbreath-single-negative-rank-placement-census.md), full rank requires 4≤k≤P/2. The [four-from-tip left-boundary proof](https://github.com/eliottcassidy2000/math/blob/d215f5b608d2ef9e995eace83d4153fb1f316459/research/fermat-gilbreath-four-from-tip-single-sign-sharp-four-source-repair.md) gives full rank there, and reflection gives the same result at j=3.

For k≥5 and P≥16 the generic lower bound is at least 1+C(P−5,3), strictly above the claimed optimum. To see the monotonic lower bound, each odd k=2r+1 is no cheaper by this bound than the next even k=2r+2. At even k=2r the relevant binomial C(P−2−r,r) increases for r≤P/4: the ratio at r→r+1 has numerator (P−2−2r)(P−3−2r) and denominator (r+1)(P−2−r), and the ratio is >1 for 1≤r≤P/4−1. For k=4 and j≤2, the initial nonzero index is ≤1, giving the larger lower bound 1+C(P−3,3). At P=8, those positions are covered by the exact width-eight frozen ranks: only j=0 and j=3 have full rank, and the left-boundary cost is 31.

It remains to optimize k=4,j=3. Any tape with z_0 or z_1 nonzero costs more than the candidate for P≥16 by the same 1+C(P−3,3) bound. At P=8 that bound is 11, so use the following separate inequality. In any width with k=4,j=3 write t=(a,b₁,c,e) for the four Newton coefficients and B=z_4≥0. The first four z entries are
```
z_0=B+2c+e, z_1=z_0+a, z_2=z_0+2a+b₁, z_3=z_0+3a+3b₁+c.
```
These follow from Σ_(i<3)y_i−y_3=−2c−e and the inversion. All coefficients are nonnegative. At P=8 the weights on z_0…z_4 are (15,10,6,3,1). Requiring y_3=a+3b₁+3c+e≥1, the respective costs above the initial source constant of taking each variable equal to one are 31,15,71,34, so b₁=1 is minimum. For P≥16, z_0=z_1=0 forces B=a=c=e=0, and b₁≥1. In every case the minimizer takes y=(0,1,2,3), z=(0,0,1,3,0). Finish with the smallest nonnegative inverse-row constants (all zero except the final source constant one). The peak is exactly 1+C(P−4,2)+3(P−5), as stated.

This optimizes integer tapes in the weak comparison model only. It is not a strictly oriented or prime-admissible tape bound and does not prove Gilbreath.
