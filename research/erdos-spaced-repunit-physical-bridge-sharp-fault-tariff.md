# Exact physical fault tariff for every spaced repunit bridge

Status: proved. Extends the [contiguous 7t fault theorem](https://github.com/eliottcassidy2000/math/commit/a1cc6b7dca19b8a60a29ab7544560d985e0599bf) to arbitrary spacing h, where the contiguous rolling-count argument by itself does not apply.

For t>=1, h>=1 put

    k=9t+1,   M=1+10^h+...+10^((k-1)h),   C=(M-1)/9.

Consider literal decimal multiplication with input digits 6/7, and arbitrary output decimal digits. A fault is a literal output outside {6,7}. A bridge connects the marked all-6 and all-7 carry basins in either direction (normalized raw carries 0 and C). Then

    minimum faults = 7 t h,
    shortest length attaining this minimum = 9 t h,

and the shortest minimum-fault bridge is unique in each direction: feed only the opposite-color input until reaching the other marked endpoint.

## 1. Retain the physical carry in its expanded geometric tape

Extend a finite bridge by the two constant rails. Reverse reading if necessary so digits i increase to the right in the usual expansion. Subtract six from the input and output digits, writing binary u_i and physical v_i in {-6,-5,...,3}. A clean v is 0 or 1. Then the spaced repunit convolution and its actual normalized carry satisfy

    w_i=sum_(j=0..k-1) u_(i+jh),
    w_i+c_(i+1)=10 c_i+v_i.

Indeed M=1 modulo9, so the baseline subtraction gives zero fractional correction, and the original raw numerator 6+w_i has the stated ordinary digit normalization. On the constant rails (w,c,v)=(0,0,0) and (9t+1,t,1). The bounded convolution carry lies in [0,t]: positivity gives c>=0 and the upper bound follows from 9 max c<=k+6=9t+7 (or from the geometric tail formula).

Write

    d_i=c_(i+h)-c_i,     y_i=10c_i+v_i=w_i+c_(i+1),
    f_i=1[v_i not in {0,1}].

Since w_(i+h)-w_i belongs to {-1,0,1}, comparing carry equations gives |10d_i-d_(i+1)|<=10. Taking the supremum over i, bounded integrality gives |d_i|<=1: if the largest absolute value were D>=2, 9D<=10 would fail. Hence y_(i+h)-y_i belongs to [-2,2] and is exactly

    Delta y_i = Delta w_i + d_(i+1).

This step is what permits coupled lanes, not independent carry phases.

## 2. A telescoping fault potential with a paid signed seam

Let F on the integers count the forbidden residue increments, meaning

    F(x)-F(x-1)=1[x mod10 not in {0,1}].

In particular F(10t+1)-F(0)=8t. Since v_i differs from y_i by an integer multiple of 10, f_i=F(y_i)-F(y_i-1).

For a bridge oriented from the low constant rail to the high constant rail as i increases, define the surplus at i by

    R_i=f_(i+h)+d_(i+1) - (F(y_(i+h))-F(y_i)).

If d_(i+1)=0, Delta y<=1, so R_i>=0. If d_(i+1)=1, Delta y<=2 and at most one extra forbidden increment can be skipped, so again R_i>=0. If d_(i+1)=-1, Delta y<=0; then R_i>=0 except possibly when f_(i+h)=0, and in that case R_i>=-1.

Now observe the crucial compensation: whenever d_j=-1,

    v_(j+h)-v_j = Delta y_j+10.

Because v lies in [-6,3] and Delta y in [-2,2], Delta y is -2 or -1, v_j is -6 or -5, and v_(j+h) is 2 or 3. Thus y moves backward by one or two places entirely within ONE forbidden residue run (from residue 4 or 5 to residue 2 or 3). It follows that F decreases by at least one and f_(j+h)=1. Consequently

    R_j>=1+d_(j+1)+1>=1.

Map each possible negative surplus R_i to j=i+1, the associated falling carry edge. The map is injective, and every such j has positive surplus at least 1. No such j is itself a negative-surplus site, since its target is faulty. Hence sum_i R_i>=0.

All sums are finite after extending by the constant rails. Telescoping separately along each of the h lanes gives

    sum_i (F(y_(i+h))-F(y_i)) = 8th,
    sum_i d_(i+1) = th.

Therefore the literal fault count obeys sum_i f_i >=8th-th=7th.

For the reverse orientation define instead

    R'_i=f_i-d_(i+1) - (F(y_i)-F(y_(i+h))).

A negative surplus can occur only at d_(i+1)=1; then it is at least -1. At j with d_j=1 we have v_(j+h)-v_j=Delta y_j-10, so Delta y is +1 or +2, v_j is 2 or 3, and v_(j+h) is -6 or -5. Thus F increases by at least one along a wholly forbidden run and f_j=1, giving R'_j>=1. Pair each negative surplus with its j=i+1 as before. Reverse telescoping gives 8th and -sum d=th, hence the same 7th lower bound. No complement symmetry of arbitrary faulty output digits is assumed.

## 3. Sharpness and exact shortest length

Feed all opposite-color inputs, so w runs monotonically between the two constant values. Every intermediate count 1,...,9t occurs for exactly h consecutive digits. In both orientations the actual carry equation is c_i=floor((6+w_i+c_(i+1))/10). At w=9j+r (0<=r<=8), monotone sweep gives c_i,c_(i+1) in {j,j+1}. Carry j+1 drops by the r=2 stage when reading decreasing w from right to left; when reading increasing w right-to-left it rises by r=4. Thus r=0,1 always have incoming carry j and clean digits 6,7. For every residue r=2,...,8 the actual output is (6+r+epsilon) mod10 with epsilon in {0,1}, always outside 6/7. The step therefore has exactly 7th faults.

For the RAW multiplication carry c_raw in [0,C], reading L all-one digits starting from 0 maximizes c_raw at

    floor((C+7/9)(1-10^-L)),

and reading L all-zero digits starting from C minimizes it at

    floor(2/3+(C-2/3)10^-L).

These identities follow by iterating the affine integer quotient (floor composition). The first reaches C iff 10^L >= (M+6)/7; the second reaches 0 iff 10^L > (M-7)/3. Both thresholds first occur at L=(k-1)h=9th, since 10^((k-1)h)<=M<(10/9)10^((k-1)h) and k>=10. Changing any one input digit of that shortest all-opposite bridge changes the pre-floor value by at least M/10^L>=1. Thus no other length-L bridge can attain the marked endpoint. This proves the shortest-length and uniqueness statements.

Direct BigInt controls checked 1<=t<=3,1<=h<=4, both directions: all step bridges have exactly 7th physical faults. A separate complete 0-1 shortest-path search also checks (t,h)=(1,1),(1,2),(2,1), giving minima 7,14,14. The proof above is independent of those finite tests.

## Archive routes

- [July THM-1520 graded charge telescoping](https://github.com/eliottcassidy2000/math/commit/a1ce61846ae87f51db57f8b0b8f17a1f134fafac) suggests tracking the grade where cancellation is allowed rather than assuming a clean complement. Here the signed carry derivative is paid at the next marked site; no Gaussian-moment assertion is imported.
- [July JointRateCore signed telescoping engine](https://github.com/eliottcassidy2000/math/commit/6e7eb6644c1bcd50d20c49db240c3f216b4e3473) keeps the endpoint charge independent of the spread of the interior. Here summing the h lane potentials gives exactly 8th, with th furnished by the carry seam even if individual lanes fluctuate.
- [March surplus and arc-flip path potential](https://github.com/eliottcassidy2000/math/commit/163a5b0bea275907d3da10bee35136950a854944) motivates certifying a whole path by local increments. The present surplus may be negative locally; the injective neighboring compensation is what gives the valid global path bound, not a pointwise monotonicity claim.

No pi-specific digit occurrence or unrestricted square-quotient claim follows.
