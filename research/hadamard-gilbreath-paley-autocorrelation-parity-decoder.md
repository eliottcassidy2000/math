# Centrally marked Paley supports: exact overlap parity and the four mod-8 classes

The [full named covariance](https://github.com/eliottcassidy2000/math/blob/c4a75074cb7859f86fbdc749c32bbdbc606b7c28/research/euler-gilbreath-paley-ramp-full-autocovariance.md) recovers overlap counts for p≡3 mod 4. The ramp set A={X : X,10−X are nonzero nonsquares} is symmetric about 5, so these counts recover the actual named support, not merely its two-point statistics.

## A bit from each overlap

In any finite abelian group of odd order let A be symmetric about c and b(t)=|A∩(A+t)|. The involution x↦2c+2d−x on A∩(A+2d) has one possible fixed point c+d. Hence
```
1_A(c+d) = b(2d) mod 2.
```
Thus full autocorrelation recovers a centrally symmetric support up to translation if the center is omitted, and recovers it exactly when the center is marked. In the named ramp convention b(t) was recorded at translation 8t, so its parity gives the bit at 5+4t. A direct check covered all 16,380 centrally symmetric subsets of the odd cycles from order 3 through 25, with the center fixed.

## What if only raw integer second moments are saved?

Write C for nonzero nonsquares, N(h)=sum_x 1_A(x)1_C(x+h), and R(t)=sum_h N(h)N(h+t). Reindexing the lag by any nonzero multiplier does not change the result. Suppose a=|A| is known and the center is marked.

- **p=3 mod 8:** One raw bit per lag suffices. More generally for p=3 mod 4 the difference-set formula is R(t)=((p−3)/4)a²+((p+1)/4)b(t). Thus knowing R modulo 2^(v₂(p+1)−1) is sufficient, and this power is sharp uniformly on the symmetric-support class. At every smaller power the raw moment vector is constant on supports of the same size. The statement of sharpness is for p≥7, where there are distinct reflection pairs of size two.
- **p=7 mod 8:** The raw parity alone is constant at fixed cardinality. This is the same formula with even overlap coefficient.
- **p=5 mod 8:** Raw parity again suffices, with a different inverse.
- **p=1 mod 8:** Raw parity can fail even for different supports of the same size and the same known center.

For the last two assertions recenter A, write group-ring convolution over F₂, let J be the all-one vector, Q the nonzero-square vector, and let δ be the identity. By symmetry of C for p=1 mod 4, the raw second moment is (A*C)^2. Squaring is the coefficient permutation given by doubling, so the received parity gives U=A*C after undoing doubling. For p=5 mod 8 the second supplement to quadratic reciprocity gives C²=Q and Q+C=J+δ. Hence
```
A = U*(C+δ) + (a mod 2)J.
```
For p=1 mod 8, C²=C and C*Q=0, since |C| is even and Q=J+δ+C. Partition Q's opposite pairs evenly into two disjoint centrally symmetric supports A₁,A₂ (possible because (p−1)/4 is even). They have the same size and center, and A₁+A₂=Q gives identical raw second-moment parity vectors. This does not contradict [inversion from full first-moment counts](https://github.com/eliottcassidy2000/math/blob/be1fad0f5dac29665038c30e1d34dc2c0d3e2089/research/riemann-gilbreath-paley-shift-count-inverts-marked-ramp-support.md): those are different observations.

This is a finite-field reconstruction result for marked Paley neighborhoods, not a distribution of prime starts or an elliptic rational-rank test.
