# The fourth moving front cannot double the period

Sharpen [Gauss's many-fronts period bound](./gilbreath-many-moving-fronts-dyadic-periods.md) on the synthetic zero corridor. The first two fronts eventually settle, the third can have period two, and **the fourth cannot make it period four**. Hence for k≥4 fronts the eventual period divides 2^(k−3), not just 2^(k−2). The existing examples at widths 5,6,7,8 attain the new bound (periods 4,8,16,32). No prime realization follows.

## The two third-front cycles

After the first two fronts settle, write their values a,b. The two-front law gives 0≤b≤a unless a=0. If a=0, the third return x↦||x−b|−b| decreases toward a fixed point (it fixes x≤b and maps [b,2b] into [0,b]); thus no issue of period four. Otherwise set c=a−b. The third-front map is x↦||x−b|−c|. A nontrivial two-cycle must lie in one slope −1 interval of this piecewise-linear map: on the interval between the two cyclic values, the map has to be an isometry reversing endpoints, so each affine piece there must have slope −1. The two possibilities are:

* low: values x,y≤b with x+y=b−c=2b−a≤b;
* high: values x,y≥b with x+y=a, from the interval [b,a].

If the third front settles, a one-step 1-Lipschitz return on the fourth already gives period at most two. So it suffices to handle these alternating driver values.

## The fourth return cannot reflect a live interval

At driver value t the fourth map is ψ_t(z)=||z−t|−|t−b||. If b>0, every value z>b falls by at least b for all t≥0: for t≤b it is z−b, and for t≥b each affine piece above b is at most z−b. Also [0,b] is invariant. If the third cycle is high, every driver t≥b induces the common reflection z↦b−z on [0,b], whose two-step return is the identity. If b=0, all ψ_t(z)=||z−t|−t| are nonincreasing **along iteration** (ψ_t(z)≤z), so no new period occurs.

In the low case work on [0,b] with t,u alternating and t+u≤b. A two-cycle of the two-step return requires an interval on which the composition reverses orientation isometrically. Both stage maps must act isometrically there and on its image: if either shrinks the distance, the composition cannot restore it. One stage must increase and one decrease. Rotate the two time phases if necessary, so the increasing stage is ψ_t. Its only ascending piece in [0,b] is ψ_t(z)=z+b−2t on max(0,2t−b)≤z≤t. The other stage's descending piece is either ψ_u(w)=b−w or ψ_u(w)=2u−b−w. The resulting reflection has endpoint sum respectively 2t or 2(t+u−b). In the first case both original endpoints are ≤t, so their sum can be 2t only if they coincide. In the second case the sum is nonpositive because t+u≤b, again impossible for distinct nonnegative endpoints. Thus the two-step return fixes every cyclic orbit.

The extra factor of two is therefore unavailable at the fourth front. The general one-dimensional isometry argument still bounds every subsequent front by a factor of two, giving the claimed divisor of the period. This is a stricter nonlinear corridor bound rather than a statement about its XOR shadow.
