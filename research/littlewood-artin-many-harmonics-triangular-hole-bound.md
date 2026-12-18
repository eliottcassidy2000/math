# The triangular torus hole improves the long-spectrum horizon bound

Let T_k be the shortest normalized horizon for a positive correlated exact clock for {0,δ,…,kδ}. Write d=floor((k+1)/2), θ=π/(d+1), and c_0=arccos(2cos θ−1). For k>=3,
```
4π−T_k <= 2 c_0 + 2 θ .
```
The [square-hole bound](https://github.com/eliottcassidy2000/math/blob/46edad3862ece6050cd3df4f1f25692ff7927596/research/riemann-artin-many-harmonics-optimal-horizon-asymptotics.md) is 4c_0. The new constant is strictly smaller and asymptotic to 4(√2+1)π/k, versus 8√2π/k. The independent construction still shows 4π−T_k>=4π/(k+1); the leading optimum is not settled.

## Fit the same polynomial into the whole missing corner

At horizon T<4π set g=4π−T. For residues x,y in [0,2π) put A=2π−x and B=2π−y. Nonnegative clock representatives are at least the corresponding residues, hence the clock supports only A+B>=g. The triangle cut is stronger than the inscribed empty square.

For c in (0,2π/3), the function
```
L=cos(A−c)+cos(B−c)−(1+cos c)
```
is nonpositive on that support as soon as
```
g >= 2c + 2 arccos((1+cos c)/2).
```
Indeed if one of the two cosines is at most cos c there is nothing to check. Otherwise both coordinates are strictly between 0 and 2c (there is no extra wrapped component). Let s=(A+B)/2−c and t=(A−B)/2. Then s>=arccos((1+cos c)/2), and |s|+|t|<c. The sum of cosines is 2 cos s cos t. When both cosines in this product are nonnegative it is at most 1+cos c. If either is negative then the other cannot be negative too, since that would require |s|+|t|>π. This proves the sign.

Use the normalized degree-(d−1) path sine polynomial Q from the square-hole argument. The trigonometric polynomial L |Q(e^{i(A−c)}) Q(e^{i(B−c)})|² has Fourier hex norm at most 2d−1<=k, so its expectation under any exact clock equals its torus constant coefficient. That coefficient is 2cos θ−1−cos c. It is positive for c>c_0, contradicting the pointwise support sign whenever the displayed condition on g holds. Since c_0<=π/2, let c approach c_0 from above. The arccos term then tends to θ, proving the asserted bound.

The improvement uses the same Fourier bank and sine eigenvector; it comes entirely from keeping the diagonal boundary of the missing phase region instead of throwing it away. It is a finite clock obstruction, not a result on divisor locations.
