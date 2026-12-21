# Every large optimal two-pair bank uses the same two adjacent shells

Combines [Shannon's exact finite regime](https://github.com/eliottcassidy2000/math/blob/a67afed7c9f8bea93c223c44a8b3bdcd803a2b86/research/shannon-two-hidden-pairs-two-comparison-regime-through-120.md), [Littlewood's sharp asymptotic](https://github.com/eliottcassidy2000/math/blob/f9e77cba0d7472bd2b8382ed99e031de8c7f563d/research/littlewood-two-hidden-pairs-sharp-large-site-distance.md), and the [moment stability bound](https://github.com/eliottcassidy2000/math/blob/a5ae71feece5df4b54ebe830c501703fd37aff99/research/two-hidden-pairs-all-site-asymptotic-optimal-cut-separation.md). Euler's [nine-pair cube trade](https://github.com/eliottcassidy2000/math/blob/444b239b283f8deed14810cecd1db2edf10102a9/research/two-hidden-pairs-large-bank-labeled-nonrigidity-cube-trade.md) distinguishes shell rigidity from labeled rigidity.

For all sufficiently large n, every optimal fixed bank puts all weight on the two consecutive permitted absolute imbalances s≡n mod 2 whose squares bracket n−4/3, and uses both shells. The shell weights are unique. This is an eventual exact support statement, not simply concentration near sqrt(n), not labeled rigidity, and not a claim that the finite cutoff is 26.

The earlier moment argument reduces the optimum, for n sufficiently large, to A and C, the partner swap and the shared edge with disjoint remaining edges. With the size distribution symmetrized, a dual optimum weights A by q and C by 1−q. At fixed squared imbalance z it evaluates
```
 F_q(z)=1/4+[(1−3q)m2+(2q−1)m4−(1−q)m6]/4.
```
Here m2=(z−n)/(n(n−1)); m4 is a quadratic in z with leading coefficient 1/(n)_4; m6 is a cubic with leading coefficient 1/(n)_6 and z² coefficient −(15n−40)/(n)_6. All follow from the ordered-moment recurrence in the linked note. Testing one allowed z≤1 and one nearest 2n gives m2=−1/n+O(1/n²) and +1/n+O(n^−3/2), respectively, while m4,m6 are O(n^−2) at either test. The optimal dual maximum is 1/4+O(n^−2), so these two tests force q=1/3+O(1/n). In particular both weights are positive.

For such q, the z² coefficient of F_q is
```
 (2q−1)/(4(n)_4) + (1−q)(15n−40)/(4(n)_6)
 = −1/(12n^4)+O(n^−5).
```
Its cubic coefficient is negative. Thus F_q is strictly concave on the entire interval z≥0, not merely near balance. At most two allowed z values maximize it, and if there are two they must be adjacent. Complementary slackness confines every optimal bank to those maxima. It also forces A=C for every optimal bank, so m2=(2m4+m6)/3 after averaging over labels. The moment stability bound gives m4=−2/n²+O(n^−3). Combining that bound with the weighted value (A+2C)/3 and the lower bound on m6 yields m6=O(n^−3). Hence E[z]=n−4/3+O(1/n). This is eventually strictly between the same two consecutive integers as n−4/3, and in particular cannot be a single allowed squared imbalance. Therefore both shells occur, and are exactly the two named in the theorem.

The weights are obtained by making A=C on the two-shell mixture. The difference A−C as a function of z is strictly decreasing near z=n: its derivative is −3/(4(n)_2)+O(n^−3), by the same polynomials. Thus the two equations (total mass one and A=C) determine unique weights. This yields an exact rational formula for every sufficiently large n by evaluating A and C at only the two bracketing integers; no global cut-layer search remains.
