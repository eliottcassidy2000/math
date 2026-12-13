# Near-saturated endpoint cooling clocks are counted by binary partitions

Input: the [exact endpoint-zero fold rigidity](https://github.com/eliottcassidy2000/abstract-structures/commit/d59b0622185dfbd2ff5eb064ec8fa42aca7b2168). For t>=2 integer folds, integer H>=1 and starting interval [a,a+L] with integer a>=0, ask that both ends go to zero and the entire real interval finish in [0,H]. Suppose L=(2^t-2)H-2s with 0<=s<H, initially allowing s half-integral if L is odd.

**Classification.** The first driver must be the midpoint a+L/2 (so L must be even). Write the remaining drivers c_i=2^(t-i) H - e_i for i=2,...,t. The allowable sequences are exactly those with
```
  sum_i e_i = s,
  e_i >= sum_{j>i} e_j for every i.
```
In particular u_i=e_i-sum_{j>i}e_j are arbitrary nonnegative integers with s=u_2+2u_3+...+2^(t-2)u_t. The generating function for counts in the near-saturation range is the truncation at degree H of the product over j=0,...,t-2 of (1-z^(2^j))^(-1).

**Proof of necessity of exact centering.** Write M=2^(t-1). The pre-last function has at most M monotone pieces, each slope of absolute value one. Its endpoint values are both the last driver, and every value lies within H of that driver. The first and last pieces have length at most H, all others at most 2H. Since the span deficit is less than 2H, all M pieces must occur. Their first t-1 binary fold generations therefore all attain full splitting. On the two halves of the first fold, the remaining pre-last map is the same function of distance from the first crease. Each half contains exactly M/2 monotone pieces. The two terminal distances consequently lie in the same strictly monotone outer piece of this remaining function (or its closure). Their equal pre-last heights force their equality.

**The deficit coordinates.** Let v_i be the leftmost crease at stage i<=t-1. Full doubling puts it at boundary number M/2^i of the final pre-last partition. The map has slope -1 on the leftmost piece after each fold: it is reflected at the first stage, and subsequent new leftmost creases occur below that piece's left-hand height. Thus c_1-a=v_1-a, c_i=v_(i-1)-v_i for 2<=i<t, and c_t=v_(t-1)-a. These are disjoint sums of piece lengths on the left half. Comparing their individual caps (H for the first piece and 2H for each later one) gives e_i>=0 and total deficit s.

**Sufficiency and remaining necessity.** After the midpoint fold the range starts at [0,sum_{i>=2} c_i], and the marked two ends are the upper endpoint. At each remaining step the current maximum U is at least the remaining sum and hence at least c_i. The new maximum is max(c_i,U-c_i), while both marked ends descend by the next c_i and finish at zero. Unwinding yields final maximum max_{i>=2}(c_i-sum_{j>i}c_j); substituting the dyadic bases turns it into H+max_i(sum_{j>i}e_j-e_i), giving exactly the stated inequalities.

At deficit 2H, centering can fail: on [0,4H], the three drivers (H,2H,H) send both ends to zero and cap the entire image at H, but the first driver is not the midpoint. This is a theorem about chosen integer drivers, not actual prime occurrences.

Checks: enumerated all fitting words for small H<=3, t<=4 and three integer starting positions (60 fitting words); independently checked the deficit criterion on 2,042,958 nonnegative deficit tuples, H<=16 and t<=9.
