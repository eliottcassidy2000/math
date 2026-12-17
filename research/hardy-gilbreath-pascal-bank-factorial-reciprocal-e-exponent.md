# Universal Pascal banks have a factorial law with exponent 1/e

Use the [all-order exact growing bank](https://github.com/eliottcassidy2000/math/blob/36e70a8a52fc7fb20cd93a79e20101b0bb35fd92/research/fermat-gilbreath-universal-positive-pascal-bank-exact-all-orders.md). Let y_n=x_n−x_(n−1) be its last gap and D_n=Δ^n x_0 its full signed Pascal difference. Then for an absolute A>0,
```
D_n/y_n = 1/e + O(1/n),
y_n = A (n−1)! n^(−1/e) (1+O(1/n)),
x_n = A (n−1)! n^(−1/e) (1+O(1/n)).
```
The exponent is the reciprocal of Euler's number, not an empirical fit. This is the growing prefix shared by capped banks, not the geometric tail at any one fixed cap.

The exact binding rule gives y_(n+1)=n y_n+1−D_n, and the all-order proof shows 1≤D_n≤y_n. Therefore (n−1)y_n≤y_(n+1)≤n y_n. In gap coordinates the normalized Pascal sum is
```
D_n/y_n = Σ_(k=0)^(n−1) (−1)^k binom(n−1,k) y_(n−k)/y_n.
```
For k≤n−2 the coefficient magnitudes lie between 1/k! and ((n−1)/(n−k−1))/k!, by multiplying the adjacent growth bounds. For k≤n/2 their difference from 1/k! is O(k/(n k!)); beyond n/2 the upper bound is (k+1)/k!. The last term is negligible since y_1≤y_2 and y_n≥(n−2)! y_2. Thus the sum differs by O(1/n) from Σ_(k≥0)(−1)^k/k! = 1/e.

Put a_n=y_n/((n−1)! n^(−1/e)). The binding rule now gives
```
a_(n+1)/a_n = (1 − 1/(en) + O(n^−2)) (1+1/n)^(1/e) = 1+O(n^−2).
```
The product converges to a finite positive limit A with tail O(1/n). Finally y_n≥(n−2)y_(n−1), and the earlier gaps grow by at least a factor 2 after the small prefix, so x_(n−1)=O(y_(n−1))=O(y_n/n). This transfers the asymptotic to x_n.

In particular the exact prefix has a polynomial saving n^(1/e) over its bare factorial scale. No assertion is made about prime occurrence height.
