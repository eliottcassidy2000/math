# Every inverse-order coefficient of the factorial Pascal law is recursively determined

The [leading factorial law](https://github.com/eliottcassidy2000/math/blob/227392bd76be72f8cbd9f45758d6d1ea487d322a/research/gilbreath-positive-pascal-bank-euler-factorial-asymptotic.md) and the [first finite-order correction](https://github.com/eliottcassidy2000/math/blob/19e2485b4d0b76fc07a0f2e605df53f6f0ea738c/research/gilbreath-positive-pascal-bank-euler-factorial-asymptotic.md#first-finite-order-correction) extend to a complete inverse-power asymptotic expansion. With c=1/e and U_r=X_(r+1)/X_r, the next term is
```
U_r = r−c+(c²−1)/r+(-c³+c²−2c−4)/(2r²)+O(r^(-3)).
```
At every order the coefficient is a rational polynomial in c. This concerns the exact all-order optimum before prime selection.

## A recursive coefficient rule

Use the signed Pascal recurrence
```
U_r−r = 1/X_r + ∑_(k≥2) (−1)^(k+1)/k! · ∏_(i=0)^(k−1) (r−i)/U_(r−i−1),
```
where the sum is through k=r (the last original term has X_0=0; interpret its product through that original ratio, not division by X_0). To compute the coefficient of r^(-j), truncate the input expansion of U_n after n^(-(j−1)), substitute n=r−i−1, expand the finite product through degree j, and apply the signed factorial moment functional in k. The coefficient of r^(-j) on the right never uses the coefficient of n^(-j) of U_n: division by r−i shifts it down by one more order. Each product coefficient is polynomial in k and in the finitely many earlier coefficients. The signed factorial moments of any polynomial in k are in Q[c], by expanding into falling factorials and evaluating the exponential series at −1, then deleting k=0 and k=1. This proves the recursive claim.

For rigor at each fixed order j, use k≤ceil(log r) and Taylor-expand the individual ratios. The inputs have uniform error O_j(r^(-j−1)) there after division by r−i. The product expansion remainder is O_j((1+k)^C_j r^(-j−1)) for some constant exponent C_j: each factor is 1+O(1/r), and summing remainder terms and products of more than j increments gives such a bound. Summing with 1/k! removes that polynomial. For k>ceil(log r), use the envelope binom(r,k)X_(r−k)/X_r ≤ r(r−1)/[k!(r−k)(r−k−1)] for k≤r−2, and the monotone bound on the tail given in the leading-law proof. Equivalently bound the alternating tail by its first term. That is smaller than every power of 1/r, as is 1/X_r. The same holds for the polynomial moment tails. This justifies induction on j without claiming convergence of the resulting formal series.

## The second inverse-order term

Put A=1+c and b=c²−1. For n=r−i,
```
log(n/U_(n−1)) = A/n+(A²/2−b)/n²+O(n^(-3)).
```
The coefficient of r^(-2) in the k-fold product is therefore
```
A·k(k−1)/2 + (A²/2−b)·k + A²·k²/2.
```
The signed moments over k≥2 of k(k−1), k, and k² are respectively −c, c−1, and −1. Applying them yields the displayed coefficient. The marked endpoint slots remain essential: restoring either skipped factorial moment changes the recurrence.
