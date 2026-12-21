# Componentwise smallest fixed probes for the linear Gilbreath chamber

Extend the [unimodular seam observer](https://github.com/eliottcassidy2000/math/blob/c556fef47b58e541e02b07899fc31bf32c600554/research/gilbreath-fixed-large-probe-unimodular-seam-observability.md). Fix depth h and initial integral diagonal d in the full box [0,H]^h. Require each of h common nonadaptive probes x_0,...,x_(h-1) to keep every subtraction nonnegative, for every d. Within this specified chamber the unique componentwise least probe bank is

    x_k = H sum_{0<=j<=k, j even} binom(h,j+1) binom(h+k-j-1,k-j).

The formula permits a comparison to equal zero. For strictly positive comparisons add binom(h+k,k) to x_k. Both give precisely the same unimodular recovery matrix as the original construction.

## Proof of minimality

In the proposed chamber, let L be the strictly lower triangular all-ones matrix and let one denote the all-ones column. The linear state is d_(k+1)=x_k one-L d_k and the final fold output is x_k-one^T d_k. The latter equals

    w_k + (-1)^(k+1) one^T L^k d,
    w_k = sum_{j=0}^k (-1)^(k-j) binom(h,k-j) x_j.

The probe coefficient follows from one^T L^m one=binom(h,m+1). A final nonnegative difference is sufficient for every intermediate one: inductively all diagonal coordinates are nonnegative, so any partial sum subtracted from the probe is at most the complete sum. Conversely the final comparison is one of the required comparisons. The coefficients in one^T L^k are nonnegative with sum binom(h,k+1). For even k the worst initial state is all H, and for odd k it is all zero. Thus the exact conditions are w_k >= H binom(h,k+1) at even k and w_k >=0 at odd k. For strict integer comparisons add 1 to both right-hand sides.

The convolution from x to w has generating series (1-z)^h, so its inverse is (1-z)^(-h), with strictly positive coefficients. Thus setting w to its pointwise lower bound is feasible and gives pointwise least x; any extra slack at one step raises that probe and every later one. In the strict case the inverse image of a constant sequence of ones has coefficients binom(h+k,k).

For h=3 and H=7 the least nonnegative-chamber bank is (21,63,133), versus the earlier valid illustrative (32,128,512); the least strict bank is (22,67,143). A direct check tested all corners of [0,7]^h through depth eight. For every k<h the general size is at most H 2^h binom(2h-2,h-1), hence O(H 8^h), rather than the previous sufficient h-fold factor at each stage.

This is optimal magnitude in this fixed sign chamber on the full diagonal box. It neither optimizes over other sign chambers nor assumes these numerical probes occur as prime half-gaps. The alternating worst corners are why a single scalar worst-case bound on the previous probes spends more than necessary.
