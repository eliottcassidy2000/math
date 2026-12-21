# At five shadows the dyadic saving in third-row moment degree disappears

For three shadows the [sharp moment-degree cutoff](https://github.com/eliottcassidy2000/math/blob/b4302d43633f3cd0b98bfed896194ef2ce8a5891/research/erdos-gilbreath-three-shadow-sharp-moment-degree-for-target.md) has two binary exceptions. For four shadows including a+2b, there is one exception. For **five or more** shadows of the type below, the cutoff at depth three always equals the full-board cutoff. The point is the loss of a different number of cells at the left and right borders, not the dimension of the target rank.

## Many-shadow kernel and all-depth test

Keep both coordinate marginals, the diagonal a+b, and the m distinct extra diagonals a+s_i b with integers s_i≥2. For k-by-l cells, two boards agree on all these shadows iff their difference is FQ, where
```
F=(x−1)(y−1)(x−y)∏(y−x^{s_i}).
J=deg_total Q max=k+l−6−Σs_i−m .
```
If either bound deg_x Q≤k−3−Σs_i or deg_y Q≤l−3−m is negative, the shadows already determine the board; assume both nonnegative. The factors are distinct prime polynomials: for a weighted diagonal, specialization y=x^s has kernel (y−x^s). Coordinate marginals and the ordinary diagonal are analogous. Thus common divisibility gives their product over the integers and also over F2. In local variables X=x−1, Y=y−1, the lowest nonzero homogeneous term of F has degree 3+m (each extra factor has linear term Y−s_i X, still nonzero mod 2). Its multiplication is injective. Therefore moments through degree D kill the local Q layers through D−3−m, and full recovery has sharp degree J+3+m.

For the marked diagonal tape differentiate in x and multiply by x, then set x=y=z. Only the derivative of x−y survives. Modulo two its j-th local Q layer has tape proportional by a binary scalar to
```
A_j=z^(m+1)(1+z)^(j+2)∏(1+z^(s_i−1)).
```
Every j≤J occurs, and takes coefficient one for a suitable monomial in X,Y. At depth d, multiply by (1+z)^d and read exactly degrees d through L−1, where L=k+l−1. The sharp moment-degree cutoff is 3+m plus the greatest j for which that window is nonzero. If no such j exists, no moments are needed. This extends [Euler's four-shadow rank](https://github.com/eliottcassidy2000/math/blob/5fcaddcaff86033fdec7db0c94b8f56bf6f62970/research/euler-gilbreath-four-shadow-target-rank.md) in a different resource: the highest degree, not the number of reads.

## Surviving top mode and the single four-shadow exception

The highest term of A_J is in degree L−m−2 and has coefficient one. After multiplication by (1+z)^d its degree is L−m−2+d. For d≤m+1 this lies in the measured window and no lower term cancels it. Thus the full degree is necessary and sufficient through depth m+1. In particular m≥2 settles depth three for every choice of the extra slopes.

For m=1 and s_1=2, at depth three the top local layer contributes z²(1+z)^(L−2). The measured coefficients ask for a binary submask of L−2 in [1,L−3]. This exists except when L−2 is a power of two. On that boundary the next layer survives (its highest term is measured), so the cutoff drops by one, or vanishes if J=0. Else the full-board degree L−4 is sharp. The result is for general signed integral trades and parity output, not for realizing all extremal trades with consecutive primes.
