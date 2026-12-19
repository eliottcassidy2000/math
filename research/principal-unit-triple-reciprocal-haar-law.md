# Haar detection of reciprocal triples at every prime and depth

Extend the [all-odd frequency law](https://github.com/eliottcassidy2000/math/blob/5a7bf7afa6d0e42d95c4adf62aec0a4644f3818d/research/dyadic-reciprocal-triple-first-separation-haar-law.md) to an anchored 3×3 chart whose four free entries are independent Haar elements of 1+p^a Z_p, a≥1. For every p, increasing a by one multiplies the detection probability by 1/p and shifts the entire finite first-cap distribution by three. This is an ordinary local lattice result.

Write the entries as 1+p^a(x,y,z,w). For i=v_p(x), b=v_p(y), c=v_p(z), a detection requires b+c≥i, since otherwise both determinant valuations are 2a+b+c for every w. In the eligible case, the two determinant valuations are 2a+i plus the depths from the two integral anchors yz/x and yz(1+p^a x)/E, where E=x+p^a x(y+z)−p^a yz also has valuation i. Put h(y)=v_p(y)+v_p(x−y). The two anchors agree to depth m=a+h(y)+h(z)−2i, by subtracting them. For detection w must occupy one of the two diverging child balls of depth m+1. The conditional probability is 2p^(−m−1), and the first distinguishing cap is 2a+i+m+1. This proves the shift and thinning law directly, since eligibility and the h-values do not depend on a. For p=2 the probability ever is therefore 2^(1−a)·2/31 and the first-cap atom at 3a+3 is 2^(1−a)·9/256.

For odd p the first-cap atom at 3a+1 is exactly
```
2(p−1)(p−2)^2 / p^(a+4).
```
Indeed h(y)+h(z)≥2i on the eligible set, so i must be zero for this first cap. Then h(y)=h(z)=0 means y,z each avoid the two distinct residue classes 0 and x. Multiply their probability by P(i=0) and 2p^(−a−1).

A closed form for the total detection probability at any prime is
```
2(p−1)p^(−a−2) [
   2LH ((1−p^(−2))^(−1)−(1−p^(−5))^(−1))
 + H²/(1−p^(−5))
 + (1−1/p)² p^(−4)/((1−p^(−2))²(1−p^(−5)))
],
L=(1−1/p)/(1−p^(−3)),  H=(p−1)/(p+1).
```
For fixed i the weighted sum of p^(−h) over b<i is L(1−p^(−3i)); over b≥i it is Hp^(−3i), obtained from the two special residue classes of y/p^i (there are p−2 other classes). Multiply the high-high and high-low terms by p^i and sum geometric series for the first two summands. For two low terms write b+c=i+t, with i−1−t choices, and then i=t+2+j. Summing (j+1)p^(−5t−2j−4) yields the last summand. The outer factor includes the valuation weight of x and the two-child detection probability. This law does not rely on an arithmetic distribution of input charts.
