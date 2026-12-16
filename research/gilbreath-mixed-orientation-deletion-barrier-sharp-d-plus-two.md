# The exact mixed-orientation deletion barrier is d+2

2026-12-16. The previous [additive logarithmic bound](https://github.com/eliottcassidy2000/math/blob/356c8fea6bdc515f46c2b751e96ed42b8e862472/research/gilbreath-mixed-orientation-deletion-barrier-additive-log.md) can be sharpened to the exact answer. For depth d≥3, **d+1 labels can enforce a mixed orientation, but d+2 cannot** if the same strict direction word must hold on every selected d+1-subset. By restricting a larger catalogue this also excludes every K≥d+2. This is an obstruction to a deletion-blind sieve catalogue, not to mixed orientations in actual consecutive primes.

Reflect and negate the catalogue if necessary so that all comparisons after the gap row start upward. Let r≥3 be the first signed difference order at which the direction reverses. All signed differences at orders below r are then strictly positive on every selected list. The signed difference at order r must be negative. We find a selected list where it is positive.

Write u=x_(r−1), v=x_r, w=x_(r+1), and let C_s be the constant part of the order-s difference on the list consisting of x_0,...,x_(s−2) and two final variable entries. If C'_s uses instead x_1,...,x_(s−1) for the fixed prefix, the tests at order r−1 give
```
v > (r−1)u−C_(r−1),
w > (r−1)v−C'_(r−1).
```
For the first test use x_0,...,x_(r−3),u,v and append d−r+1 labels. For the second, use x_1,...,x_(r−2),v,w, **prepend x_0** and append d−r labels. Exactly d+2 original labels suffice for both. The target order-r test uses x_0,...,x_(r−2),u,w and appends d−r labels. Its signed value satisfies
```
w−ru+C_r > ((r−1)^2−r)u+C_r−(r−1)C_(r−1)−C'_(r−1).
```

## Newton coordinates make the right side positive

Let n_t=Δ^t x_0 for t=0,...,r−1 on the initial consecutive labels. All n_t for t≥1 in this range are positive. In the Newton expansion, C_s has coefficient a_(s,t)=s binom(s−1,t)−binom(s,t) on n_t (zero for t=s−1 and for t outside the fixed prefix). Shifting the prefix one position replaces n_t by n_t+n_(t+1). First ignore this shift, replacing C'_(r−1) by C_(r−1) in the displayed bound. The net coefficient on n_t is
```
binom(r−1,t) * (1 + rt − r/(r−t)).
```
It vanishes at t=0. To restore the shift subtract a_(r−1,t−1) at t≥1. This is at most (r−1)binom(r−2,t−1)=t binom(r−1,t). The remaining coefficient is therefore at least
```
binom(r−1,t) * (1 + (r−1)t − r/(r−t)).
```
This is positive for 1≤t≤r−1: at t=1 it is r−r/(r−1)>0, and at t≥2 use r/(r−t)≤r. The signed order-r test is hence positive, the required contradiction.

## Attainment at d+1

Use the Newton list n_0=0, n_1=...=n_(d−1)=2, n_d=−1. Equivalently x_i=2(2^i−1) for i<d, and x_d=2(2^d−1)−3. Every lower signed difference is positive: at its last possible location it equals 2(2^(d−r)−1)−1≥1, and elsewhere the negative Newton term is absent. The top signed difference is exactly −1. On this sole d+1-subset the absolute-difference comparisons thus have the desired final reversal. A common scaling and translation can also put all the catalogue points in a prescribed residue class.

This does not tell a sieve which subset it selects. It shows precisely that a direction word with any strict reversal cannot be made robust to even one arbitrary deletion. The obstruction is independent of the [exponential diameter required by a constant word](https://github.com/eliottcassidy2000/math/blob/d538ec6bb2fa55d37bed1590c919a15653df53e3/research/gilbreath-subsequence-template-diameter-and-mixed-orientation-barrier.md).
