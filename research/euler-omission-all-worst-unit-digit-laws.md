# All worst-case unit-digit laws form a missing-digit simplex

[The rotating-zero construction](https://github.com/eliottcassidy2000/math/blob/7df01a5b73c30f3ecedeaeaf395d1e7ec2f6669c/research/erdos-omission-unit-digit-worst-case-and-rational-period.md) gives one rational law maximizing the optimal stopping tail at every depth. The whole set of worst laws has an exact symbolic description and dimension. Let d* be the first positive depth with N=N_(d*)≥k−1, let b=N/N_(d*−1), and take k≥2. Every worst law, and only such a law, has the form

    w_i = (M_i+1−z_i)/N,

where 0≤M_i<b are integers with sum N−(k−1), and the z_i lie strictly inside (0,1). At every base-p column of the z-vector, its k digits sum to p−1. Require each coordinate expansion to be neither eventually all zero nor eventually all p−1.

Indeed worst expected cost means equality in every individual tail bound. At depth d*, the fractional parts t_i of N w_i sum to k−1, so every t_i is strictly positive. The same holds at every deeper depth. Set z_i=1−t_i. Then every common fractional tail has sum 1, and the base-p digit recurrence shows this is equivalent to digit sum p−1 in each column. A finite expansion would give a zero fractional part at some depth, so neither endpoint spelling is allowed. The depth immediately before d* must have all floors zero, which is precisely M_i<b; it also enforces every earlier bound. Conversely the column rule gives tail sum 1 by geometric summation, so these conditions recover equality at every depth. When d*=1 the depth-zero floor condition still applies; in particular the result includes the deterministic first digit at p=2.

The Hausdorff dimension of the set of worst laws is
```
log binom(p+k−2,k−1) / log p.
```
There are binom(p+k−2,k−1) weak compositions of p−1 into k digits, and any sequence of those columns has sum one in the original z simplex. At depth h the corresponding base-p boxes have side p^(-h), with pairwise disjoint interiors; their count gives the upper bound. For the lower bound, use independent uniform column choices: any ball of diameter p^(-h) meets at most a bounded number of prefix boxes, each of equal probability binom(p+k−2,k−1)^(-h). This gives the dimension by the mass bound. The excluded eventually constant spellings have probability zero under this measure: at each coordinate both zero and nonzero digits, and both p−1 and smaller digits, have positive probability. Therefore removing those spellings does not change the lower bound. The finitely many allowed M-vectors just translate and scale the set. For p=2 the alphabet is exactly the k coordinate choices; e.g. at k=3 this yields the ternary-address Sierpiński simplex of dimension log₂3. This describes the reference digit budget, not a finite prime-count law.
