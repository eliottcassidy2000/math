# The common marked Hall lift fails at exactly 2, 3, 19 and infinity over Q

This uses the [common marked lift at 3](https://github.com/eliottcassidy2000/math/blob/88a862d2b641cbec9f99c4f86abdb94dd330c76c/research/hall_paired_quartic_common_norm_point_at_three_20261214.md), not just existence of separate points. Let X be the smooth projective normalization of

    3k²=r²+1,  w²=−3r⁴−3r²−1.

**Exact local support over Q.** X has a point over Q_p precisely for p not in {2,3,19}, and no real point. In particular 19 is a good-reduction obstruction that neither separate genus-one chart sees.

For p>3, the two square roots give a geometrically connected biquadratic cover of the r-line. The quadratic and quartic have disjoint simple roots in characteristic p (the quartic is −1 when r²=−1), and their degrees are even so neither branches at infinity. Their six branch points each contribute two to Riemann–Hurwitz, giving 2g−2=−8+12=4, or genus three. The same disjoint-simple-branch construction gives smooth proper reduction at every p>3. [Hasse–Weil](https://math.mit.edu/~poonen/papers/Qpoints.pdf#page=220) gives a point for p≥47 because p+1−6√p>0; smooth Hensel lifting gives a local point. Between 5 and 43, modular witnesses (r,k,w) are:
    
    5:(2,0,2)    7:(2,2,3)    11:(2,3,4)   13:(0,3,5)
    17:(3,3,1)   23:(1,4,4)   29:(1,7,14)  31:(4,4,12)
    37:(0,5,6)   41:(9,0,9)   43:(1,12,6)

All are smooth, including k=0: then r is nonzero and w is nonzero in the residue field, so the defining gradients are independent.

At 19, the possible squares x=r² with (x+1)/3 also square are 1,7,9,11,17. The quartic values in this order are 12,2,14,2,12, all nonsquares. The points over r=∞ would require both 1/3 and −3 as squares (the square classes of k/r and w/r², respectively); −3 is square at 19 but 3 is not. Hence the special fiber has no point, and neither does X(Q_19) by properness. The obstruction already disappears over the unramified quadratic extension, by Hasse–Weil over F_(19²).

At 2, the first equation rules out every finite r. For odd 2-adic r, r²+1 has valuation 1. For even integral r it is congruent to 1 or 5 modulo 8, neither the squareclass of 3. For nonintegral r, dividing by r² gives 1+(1/r)², again 1 or 5 modulo 8. Infinity requires 3 square, impossible. At 3 the earlier common-lift criterion applies with e=f=1. At the real place the quartic is strictly negative, including its leading term at infinity.

The new read is joining on an actual image point, as opposed to asking whether each map has some point. Joining two genus-one charts here changes the genus and exposes a local obstruction even at a prime where the individual charts are smooth and have points. This is about the marked Hall family, not a general Hall-matrix or Erdős #600 obstruction.
