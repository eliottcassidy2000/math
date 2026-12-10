# Frobenius-flat jets lift exactly above a sharp ramification threshold

In [equal characteristic p](https://github.com/eliottcassidy2000/math/commit/83a25f86cf222066c52ec34bb636919a04eef130), two marked jets of length q=p^e have q identical nonzero Smith orders, each q w for gap valuation w. This need not survive a mixed-characteristic lift, even though the reduction already displays the Frobenius packets. The exact condition for lifting the flat budget is
```
v(p) >= (p-1)p^(e-1) w.
```
Below that threshold the first Smith order can also be read exactly by a carry formula. [Gauss independently found the threshold and the unequal-length extreme orders](https://github.com/eliottcassidy2000/math/commit/421dd1953923ccdc815e12104dac1c8b7569822f); the argument here reads the minimum directly from the original Hasse comparison matrix.

## Exact formula

Let O be a mixed-characteristic DVR with residue characteristic p, let rho=v(p), and let z be the difference of two integral marked nodes, with w=v(z)>0. Put q=p^e for e>=1. Prescribe q Hasse jets at each node. Besides q unit factors, the comparison has q positive Smith orders with sum q²w; the smallest is
```
lambda_min = q w + min_(0<=t<=e) [ t rho - (q-p^(e-t)) w ].
```
In particular all positive orders are q w exactly when rho >= (p-1)p^(e-1) w. This is a criterion on the base ramification and the physical gap in the same frame, rather than on the reduction alone.

To prove the formula, translate the first node to zero and split off its identity block as in the [two-point Hasse calculation](https://github.com/eliottcassidy2000/math/commit/cb500824774c003f8204cd8d22d1b0d77324c3d8). The remaining matrix entries are
```
M_(j,k) = binomial(q+k,j) z^(q+k-j),     0<=j,k<q.
```
Entries with j<=k have valuation at least q w; one diagonal entry attains it. For j>k put delta=j-k. By Kummer's theorem the coefficient valuation divided by rho counts the carries, t, in base p when adding j and q+k-j. Both summands are less than q, so the carry into the top position is compulsory and 1<=t<=e.

For precisely t carries the largest possible delta is q-p^(e-t). If it were larger, the other summand q-delta would be positive but smaller than p^(e-t); the carry must then propagate through all top t positions after having already entered the first of those positions. That forces at least t+1 carries. The asserted maximum is attained by k=0, j=q-p^(e-t). Indeed v_p binomial(q,j)=e-v_p(j)=t: use binomial(q,j)=(q/j)binomial(q-1,j-1) and the all-(p-1) digit expansion of q-1. Thus the optimal entry valuation for each carry count is exactly the value displayed. The first Smith order is the minimum of all entry valuations.

The determinant has valuation q²w: its common gap exponent is q² and the coefficient determinant is 1, by the Vandermonde of the successive falling factorials at q,q+1,...,2q-1. Consequently flatness is equivalent to the first order reaching the mean q w. In the formula the t=1 bound is necessary; it is also sufficient since q-p^(e-t) is the sum of t successive descending geometric terms, each at most (p-1)p^(e-1).

## Small examples and interpretation

* q=2 at a dyadic prime: flatness is exactly rho>=w. In the unramified case with w=1 the two positive orders are (2,2); at w=2 they begin at 3 rather than 4.
* q=4 at an unramified dyadic prime with w=1: the positive orders begin at 3, not 4. The flat threshold is rho>=2w.
* q=8 at an unramified dyadic prime with w=1: the first order is 4 rather than 8. The flat threshold is rho>=4w.

The calculation explains a concrete failure mode in lifting the gluing: a carry that is zero in characteristic p may contribute only one factor of p upstairs, and can move a defect by as many as (p-1)p^(e-1) uniformizer steps. Retain the carry valuation alongside the overlap mark if the lift is below the threshold. This does not yet compute all higher Smith orders in that range.
