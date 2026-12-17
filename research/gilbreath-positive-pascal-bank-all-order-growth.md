# At every order R the minimum positive Pascal span is Θ_R(R^n)

The [exact prefix results through order 64](https://github.com/eliottcassidy2000/math/blob/a6cf2b77936e066b334c1d687a0f7f06f9a1dc04/research/gilbreath-positive-pascal-banks-orders-through-64.md) identify the finite minimizing coordinates. A separate theorem valid for every R≥2 is that the minimum final site among normalized length-(n+1) positive Pascal banks is Θ_R(R^n). Here positive means every signed Pascal test through order R, on every subsequence of the appropriate length, is at least one. This does not assert that the exact greedy construction remains optimal above order 64.

## Upper bound

Use x_j=R^j−1. Translation cancels from any positive-order Pascal test. In the test on R^i_j pair each negative coefficient with its following positive coefficient. The ratio of coefficient magnitudes in the pair ending at slot k at order r is k/(r−k+1)≤r≤R. The powers themselves increase by at least R per selected step, so every pair is nonnegative. For even r the first positive coefficient is unpaired. For odd r the first pair has ratio 1/r<R, so it is strictly positive. Thus every test passes, and x_n=R^n−1 suffices.

## Uniform lower bound for finite banks

Let y_0=0 and choose fixed anchor indices 0,…,R−2. For every j≥R the order-R test on the anchors followed by j−1,j gives y_j≥R y_(j−1)+1−B, where B is the signed prefix sum depending only on the anchors. Write M=∑_(k=0)^(R−2) binom(R,k). Then |B|≤M y_(R−2). Set D=(B−1)/(R−1), so iteration gives
```
y_n ≥ R^(n−h)(y_h−D)+D.
```
The order-two test on 0,j−1,j gives y_j≥2y_(j−1)+1 for j≥2. Choose h≥R depending only on R, with 2^(h−R+2)≥2M+2. If R>2 this ensures y_h≥(2M+2)y_(R−2), and for R=2 we have B=0. In both cases y_h≥1. If D≥0 then D≤y_h/2; if D<0 the contribution (1−R^(n−h))D is nonnegative. Therefore y_n≥R^(n−h)/2 for every feasible prefix with n≥h, uniformly in the size of its early sites.

The last negative coefficient fixes the growth exponent; the initial anchor determines an additive offset, not a competing exponent. This argument does not certify prime selection or the Gilbreath leading column.
