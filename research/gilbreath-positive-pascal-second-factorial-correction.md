# The next correction to the optimal Pascal bank is e^(-2)−1

The [factorial asymptotic](https://github.com/eliottcassidy2000/math/blob/227392bd76be72f8cbd9f45758d6d1ea487d322a/research/gilbreath-positive-pascal-bank-euler-factorial-asymptotic.md) for the increasing-order optimum supplies X_(r+1)/X_r = r−c+O(1/r), c=1/e. Feeding this estimate into the same marked Pascal sum gives the next exact term:
```
X_(r+1)/X_r = r−c+(c²−1)/r+O(r^(-2)).
X_r = C (r−1)! r^(-c) [1+(1+c/2−c²/2)/r+O(r^(-2))].
```

By the [all-order recurrence](https://github.com/eliottcassidy2000/math/blob/64fea4164bc164bf4ad4871f1412cf637cd9c8f2/research/gilbreath-positive-pascal-banks-uniform-all-order-proof.md), the ratio minus r is the alternating sum of A_(r,k)=binom(r,k) X_(r−k)/X_r with signs (−1)^(k+1), starting at k=2, plus 1/X_r. The starting index matters: the two endpoint slots have already been read.

For k≤r/2, write k! A_(r,k) as the product over i=0,…,k−1 of (r−i)/(X_(r−i)/X_(r−i−1)). Each denominator is r−i−1−c+O(1/(r−i)). Taking logs gives
```
log(k! A_(r,k)) = k(1+c)/r + O(k²/r²),
k! A_(r,k) = 1+k(1+c)/r+O(k²/r²).
```
The estimates are uniform throughout this range: expand 1/(r−i) around 1/r and note k/r is bounded. The remainder sum is O(1/r²) since ∑k²/k! is finite. The other half of the alternating sum is factorially small by the monotone-envelope argument in the first asymptotic. The constant 1/X_r is also negligible. Now the coefficient sum is
```
∑_(k≥2) (−1)^(k+1) / k! = −c,
∑_(k≥2) (−1)^(k+1) k / k! = c−1.
```
Multiplying the latter by 1+c gives c²−1. This is the signed first moment of the same factorial kernel whose mass gave −c.

Finally log((X_(r+1)/X_r)/r)=−c/r+(c²/2−1)/r²+O(1/r³). When summed through r−1, H_(r−1)−log r=γ−1/(2r)+O(1/r²), and the square-reciprocal tail is 1/r+O(1/r²). The summable remainder has tail O(1/r²). Combining these terms and exponentiating yields the second formula with the same positive constant C. No statement about prime selection is required.
