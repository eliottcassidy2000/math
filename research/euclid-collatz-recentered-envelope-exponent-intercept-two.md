# Recenter the Collatz moment: exact decay already at intercept 2

[Euler's shifted potential](https://github.com/eliottcassidy2000/math/blob/cf3b2a02a8c1ebea6b65ef7618807b2ad57a7706/research/euler-collatz-exact-exponent-lower-height-intercept.md) puts a subtraction outside the fractional power and proves the exact envelope exponent at b=3. Move the subtraction **inside** the power. The same exponent holds with the weaker height condition **n>λK+2** for every λ>0. In fact this recentered one-step family reaches b≈1.81849646 in the scalar envelope model.

Let W=max((1+1/λ)A,A+B/b) and stop on W≤1. The upper next states are W/2 and 3W/2+1/(2b), with fair parity. Set q=log(log 2/log(3/2))/log 3, ρ=((1/2)^q+(3/2)^q)/2 as in the [existing matching exponent proof](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-joint-envelope-shifted-potential-exact-decay-exponent.md). Use V(W)=(W−k)^q on W>1, and zero upon killing, with 0<k<1. Write X=W−k and δ=1/(2b).

For W>2 the two upper successor arguments of the power are respectively X/2−k/2 and 3X/2+δ+k/2, both positive before any need to discard killed children. Concavity bounds their mean by
```text
ρ X^q + (q/2)X^(q−1) [ −(k/2)(1/2)^(q−1) + (δ+k/2)(3/2)^(q−1) ].
```
Thus the positive offset in the odd step is paid by the negative offset in the even step, provided k≥1/(b(3^(1−q)−1)). Unlike a vertical subtraction, this mechanism balances the first-order drifts with opposite signs.

For 1<W≤2 the even child is killed. The surviving odd contribution is at most half X^q times (3/2+(δ+k/2)/(1−k))^q. At b=2 choose **k=11/16**. The high-zone condition follows from q<1/2 and (11/16)(√3−1)>1/2. The low-zone ratio is 17/5; its q-th power is smaller than √(17/5)<2·(3/4)^(1/4)≤2ρ (the last bound is AM–GM). This proves the drift without decimal tests. Larger b only helps.

Iterate the killed drift and use V(W)≥(1−k)^q on survivors:
```text
Pr(survives t) ≤ [ (1+1/λ−k)/(1−k) ]^q ρ^t .
```
The earlier cyclic-rotation lower bound uses only noncontracting multiplier prefixes, so it is unchanged by b. The exponent is exact in the fair parity-tail envelope, not a statement about survival of any particular positive integer.

## Threshold of the recentered one-step test

Put D=3^(1−q)−1 and U=(2ρ)^(1/q). The high-zone condition k≥1/(bD) is also necessary for this particular scalar upper-update test: it is the sign of the leading correction as W→∞. The low-zone condition is tight as W→1 from above. Its left side is increasing in k, so the best feasibility choice is k=1/(bD); the exact threshold is
```text
b ≥ [1 + (D+1)/(2(U−3/2))]/D ≈ 1.8184964611.
```
At that threshold k<1, so both arguments apply. This threshold is only for potentials (W−k)^q tested against the two scalar upper updates. It is not a lower bound for different potentials, sharper two-coordinate updates, or the true height intercept of Collatz trajectories.
