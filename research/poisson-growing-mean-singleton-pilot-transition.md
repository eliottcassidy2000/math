# The singleton occupancy read breaks at mean (r+1)/3 − 1/r + O(r⁻²)

The [fixed-pilot theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/6e7d4d42e8a4e908e1a4693757a4d273369bb5e7/marked-matching-walk/poisson-pilot-three-or-more-bins-singleton-theorem.md) keeps 0 through r−2 separately and pools the upper tail, for r report symbols and occupancy mean at most 1. The [factorial loss estimate](https://github.com/eliottcassidy2000/math/blob/3bc4d161ac2140b5353d03889cd381588a440291/research/reconnection-poisson-pilot-factorial-bit-budget.md) concerns fixed mean. Here let mean and report capacity grow together. These are quantization results for exact Poisson occupancy, not urn-TV limit claims in a different sampling regime.

Put b=r−1. For fixed c in (0,1/3), with Poisson mean λ/r→c, the singleton-prefix read is optimal for all sufficiently large r. For c in (1/3,1) it loses. The winning nearby alternative moves the final boundary one integer right: the final singleton b−1 absorbs b, and the pooled tail starts at b+1.

## Limiting comparison

For a Poisson pmf p_j, the cost of joining j,j+1 is at least M_j=p_j p_(j+1)/(p_j+p_(j+1)). The reciprocal sequence of M_j is log-convex (sum of the log-convex reciprocal pmfs), so over j≤b−2 its maximum is at an endpoint. This gives the minimum adjacent-merge penalty on that range. Any omission of a boundary between j and j+1 with j≤b−2 therefore costs at least min(M_0,M_(b−2)).

Work in units p_b and set j=0 at b. In the limit p_(b+j)/p_b→c^j, with geometric moment domination on the right. At c=1/3 the starting candidate has tail distortion 9/8 in units p_b. The two rival moves at bounded distance with no earlier omission are:
1. move the final boundary right by one, merging b−1 with b, cost M_(b−1), and leaving [b+1,∞); its gain tends to zero;
2. remove the boundary joining the last two prefix singletons, thereby merging b−2,b−1, and split the original tail. Its merge penalty at c=1/3 is 9/4 in units p_b, already larger than the entire original tail distortion 9/8, so it cannot win. In fact M_(b−2)/p_b→1/[c(1+c)], which is 9/4 at 1/3; log-convexity and p_0/p_b→∞ exclude *every* omission at or before b−2.
 
Consequently every possible improvement has the form [b−1,b+k) and [b+k,∞) after keeping all earlier singleton cells. The local problem is the **two-cell quantization of a tail starting at b−1**, not of the tail starting at b. For geometric parameter c, splitting that shifted tail after h points yields gain proportional to h²c^h/(1−c^h). At c=1/3 only h=1 and h=2 tie; h≥3 are uniformly worse, since (3^h−1)/2>h² for h≥3. Geometric domination makes the strict gap uniform as r grows. For c<1/3, h=1 uniquely maximizes gain, since h²<1+c^(−1)+…+c^(−(h−1)) for h≥2. Again the omission bound applies: M_(b−2)/p_b→1/[c(1+c)] exceeds the C distortion c/(1−c)^3 for c≤1/3. For c>1/3 and c<1 the h=2 geometric split beats h=1, enough to refute C irrespective of other partitions.

### The O(1) transition

For h=2 use the exact net gain over C: split off b from the original tail and merge it into the singleton b−1. Let G be the resulting drop in the tail loss. For q_j=p_(b+j)/p_b and λ=r/3+s,
```
q_j = 3^(−j) [1 + (3sj − j(j−1)/2)/r + O_s(poly(j)/r²)].
```
At the geometric vector q, tail and upper-tail means in j-coordinates are 1/2 and 3/2. The derivative of a minimized squared error with respect to a weight is the squared residual from its cell mean. It follows (or sum the geometric moments) that
```
G/p_b = 3/4 + [(9/2)s − 15/8]/r + O_s(1/r²).
M_(b−1)/p_b = (r−1)/(r−1+λ)
            = 3/4 − (3+9s)/(16r) + O_s(1/r²).
net gain / p_b = (81/16)(s−1/3)/r + O_s(1/r²).
```
The Taylor expansion is summable with bounded second moment remainders: truncate at j≤r^(1/4), where termwise errors are polynomial in j times 1/r², and bound the rest geometrically. Thus for s<1/3 the original singleton read is eventually uniquely optimal; for s>1/3 the unique optimum moves the last cut one step to the right. The next expansion below settles s=1/3 as well.


### One more digit: the transition is slightly below (r+1)/3

At s=1/3 let S=Σ q_j and K=Σ j q_j. The exact gain is G/p_b=K²/(S(S−1)). With a_j=(3j−j²)/2 and b_j=−j/2+j(j−1)(2j−1)/12+a_j²/2, we have q_j=3^(−j)(1+a_j/r+b_j/r²+...). Summing the geometric moments gives
```
S = 3/2 + (3/8)/r + (15/32)/r² + O(r^−3),
K = 3/4 + (3/16)/r + (177/64)/r² + O(r^−3).
```
Then G/p_b=3/4−(3/8)/r+(39/8)/r²+O(r^−3); the merge cost is 3/4−(3/8)/r−(3/16)/r²+O(r^−3). The difference is positive, (81/16)/r² to leading order. The previous expansion may be differentiated in s, by the same geometric domination bounds, yielding slope (81/16)/r+O(r^−2) locally. So the local unique crossing lies at
```
λ_r = (r+1)/3 − 1/r + O(r^−2).
```
For example, at λ=(r+1)/3 the rescaled positive difference r²(G−M)/p_b is approximately 4.67, 5.02, 5.06 for r=100,1000,10000, tending to 81/16. No global uniqueness of thresholds far from this window is asserted.
