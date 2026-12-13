# A reliability crossing enters at square-root speed at its geometry threshold

Use the symmetric masked-block [reliability curve](https://github.com/eliottcassidy2000/math/commit/4ca652baf331578b8feb9e7a3e6621c4c1bafaa2) and [the threshold at a simple width-power root](https://github.com/eliottcassidy2000/math/commit/fcf96523c4fbaeff3021e487ecee9d49885077cf). This is a local asymptotic for the finite block model, not an arithmetic gluing statement.

Write the optimized rate above the common normalization as R_i(e,D)=min_{u≥0}(F_i(u,D)+2eu), with F_i=(D+u)log₂∑p_{i,j}^((1+u)/(D+u)), p_i the normalized square-width law and D the half-perimeter. Let E_i(D)=−F_{i,u}(0,D)/2 be the saturation exponent. Suppose the width-power sums agree at a simple interior root s*∈(1,2), and set D*=2/s*. Order the two masks X,Y so that F_X−F_Y rises through zero in the dual variable u at (0,D*); this is always possible at a simple root. Then E_X(D*)<E_Y(D*).

For D>D* close enough, the local crossing lies in the zone where X has saturated and Y has not. Its position is
```
e_cross(D) = E_Y(D*) − C sqrt(D−D*) + O(D−D*),
C² = F_{Y,uu}(0,D*) [E_Y(D*)−E_X(D*)]/(D*−1).
```
In particular it is not a linear displacement in the geometric parameter.

## Proof

Let A_i be the Gibbs expectation of log₂ p_i at u=0, D=D*. Equality of the power sums makes their log partition functions identical. Differentiating F gives
```
F_{X,u}−F_{Y,u} = [(D*−1)/D*](A_X−A_Y) = 2(E_Y−E_X)>0,
∂_D(F_Y(0,D)−F_X(0,D))|_{D*} = (A_X−A_Y)/D*
                                  = 2(E_Y−E_X)/(D*−1)>0.
```
Therefore δ(D)=F_Y(0,D)−F_X(0,D) has a simple positive linear onset. Let a=F_{Y,uu}(0,D*)>0; positivity comes from the variance of log p_Y under its Gibbs law. At D>D* the Y rate drops below its saturation by
```
F_Y(0,D)−R_Y(e,D)
  = 2(E_Y(D)−e)²/F_{Y,uu}(0,D) + O((E_Y(D)−e)³),
```
as e tends to E_Y(D) from below. This is the constrained Taylor expansion: first-order optimality gives u=2(E_Y(D)−e)/F_{Y,uu}(0,D)+O((E_Y(D)−e)²), which can be substituted into the objective. The error is uniform near D* by smoothness and positive variance. Since the earlier saturation stays a fixed positive distance away, X is already saturated at this local crossing. Equate the Y drop to δ(D), use monotonic increase of the unsaturated Y rate and invert. Smoothness of E_Y allows replacing E_Y(D) by E_Y(D*) at the cost O(D−D*). In the four-block single-crossing setting, the unique global crossing must be this local one.

## Width-21 instance

For X=(2,2,8,9) and Y=(1,4,6,10), numerical evaluations (not certified decimals) give s*≈1.7658364 and D*≈1.1326078. The crossing starts at E_Y(D*)≈0.00288298 and moves left with C≈0.00486979. No numerical approximation is needed for the law or the sign of C.
