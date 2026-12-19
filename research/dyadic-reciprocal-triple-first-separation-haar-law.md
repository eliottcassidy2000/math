# Exact probability and first cap for detecting reciprocal dyadic triples

The [cap-six separation theorem](https://github.com/eliottcassidy2000/math/blob/d6f7b49bd564a65307be8a7ef4ab55df01917431/research/dyadic-all-unit-minors-inversion-sharp-cap-six.md) is a worst-case statement. For an anchored 3×3 all-unit block whose four interior entries are independent Haar odd units, the chance that entrywise reciprocation is detected at **any** cap is exactly **2/31**. The chance that it is detected already at the first possible cap, six, is **9/256**. In the remaining 29/31 of cases all minor valuations, even uncapped, agree. This is a distribution on an ordinary local model, not on the released proof's arithmetic inputs.

## Reduce the comparison to two exact anchors

Write the interior entries as 1+2x,1+2y,1+2z,1+2w in row order, with x,y,z,w independent Haar in Z₂. The determinant is 4(xw−yz). The reciprocal determinant, up to a unit, is
```
4[(x+2x(y+z)−2yz)w − yz(1+2x)].
```
Put a=v₂(x), b=v₂(y), c=v₂(z), ignoring zero-probability exact zeros. If b+c<a then both valuations are 2+b+c for every w (reciprocation changes each transformed coordinate only by a unit). Otherwise E=x+2x(y+z)−2yz has valuation a. The two determinant valuations are 2+a plus the depth of w from the two integral anchors
```
w₀=yz/x,     w₁=yz(1+2x)/E.
```
Their common depth is
```
m = v₂(w₁−w₀)
  = 1 + v₂(y)+v₂(z)+v₂(x−y)+v₂(x−z)−2a.
```
Thus they separate exactly when w lies in the common ball of depth m. Its measure is 2^(−m). Inside it, one anchor is closer than the other (there are exactly two next branches), so the smaller determinant valuation is 2+a+m and the **first distinguishing cap is 3+a+m**. Outside it depths agree forever. The 1×1 and 2×2 valuations agree identically by the preceding theorem.

## Sum the Haar weights

For fixed a, define h(y)=v₂(y)+v₂(x−y). If b<a then h=2b with probability 2^(−b−1). If b≥a, the mass of that event is 2^(−a) and h=2a+t where t≥1 has conditional probability 2^(−t). Accordingly the sums of probability times 2^(−h) over the low and high cases are
```
L_a=(4/7)(1−8^(−a)),    H_a=8^(−a)/3.
```
Average 2^(−m) over the three coordinates. For each a the outer weight, including P(v₂(x)=a), is 2^(a−2) multiplying the weighted y,z menu. If at least one y,z is high the contribution sums to
```
Σ_(a≥0) 2^(a−2)(2 L_a H_a+H_a²) = 16/279.
```
For both low, the condition b+c≥a remains. At b+c=a+t there are a−1−t pairs, for 0≤t≤a−2. Their contribution sums to
```
Σ_(a≥2) 2^(a−4) Σ_(t=0)^(a−2) (a−1−t) 8^(−a−t) = 2/279.
```
For example substitute a=t+2+j and use ∑_(j≥0)(j+1)/4^j=16/9. The total is 18/279=2/31.

To get cap six, impose a+m=3. When a=0, both h-values must be 1; the contribution is 1/64. At a=1, one of y,z must be odd and the other must have h=3; the contribution is again 1/64. At a=2, both y,z must have valuation 1, giving 1/256. For a≥3, m≥1: if both b,c<a then h(y)+h(z)=2(b+c)≥2a, and if at least one is high then that summand alone exceeds 2a. This gives the stated 9/256, independently of the earlier residue replay.

The [rank-two anchor budgets](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e8a9041be4b912a14e41f0cc909533a46ceaf741/sources/hadamard-project-zeros-rank-two-anchor-costs.md) explain why a difference valuation is a common-prefix read; the [uniform adaptive average](https://github.com/eliottcassidy2000/math/blob/ca97e807fba0644a585eb992c6e9190f567ce8be/research/rank-two-uniform-adaptive-anchor-average.md) separates worst cap from Haar frequency; and the [cactus comparison](https://github.com/eliottcassidy2000/math/blob/89649354d6c0d6dc6a9b66bee2bcf7dbddf65869/research/gauss-absolute-lattice-cactus-cap-cycle-holonomy.md) contrasts independently readable cycles with this dense coupled triple. Two anchored charts can have coincident numerical reports without being gauge-equivalent; no global Frobenius descent or Lean action follows.
