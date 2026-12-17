# An n-term factorial expansion with a sharp supergeometric remainder scale

The [all-order inverse-power recursion](https://github.com/eliottcassidy2000/math/blob/535c4f01ea9328a946bf3935e2258debd5127e31/research/gilbreath-positive-pascal-factorial-expansion-all-orders.md) is a fixed-order asymptotic. The exact [Pascal generating-function decomposition](https://github.com/eliottcassidy2000/math/blob/f4012e8664443f2b4a113e5fefb04687bbe19e33/research/gilbreath-pascal-bank-exact-factorial-constant.md) gives a different, growing-order approximation. Its basis is exact generalized binomial coefficients, **not** powers of 1/n.

Use a=1/e, b=1-a, K and E from the decomposition, and put w=1-z, E(1-w)=sum h_j w^j. For the normalized last gap g_n=[z^n]F(z)=y_(n+1)/n!,

    g_n = K sum_(j=0)^(n-1) h_j (-1)^n binom(j-b,n)
          + O(exp(-n log log n+O(n))).

In fact the entire component H(z)=F(z)-K E(z)(1-z)^(-b) has
```
liminf_n [-log |[z^n]H(z)|] / (n log log n) = 1
```
(zero coefficients count as +infinity). Thus, if one keeps the **full** branch contribution, its analytic remainder really has this supergeometric coefficient scale along a subsequence.

### Upper bounds

The exact integral for the entire component is
```
H(1-w) = -E(1-w) integral_0^1 t^(b-1)
               (e^(1-tw)+1) / E(1-tw) dt.
```
Since |J(w)|<=e^|w|-1 for J(w)=sum w^j/(j j!), E, 1/E and this entire component all have maximum modulus at most exp(O(e^R)) on |w|<=R. On |z|<=R the shift by 1 only changes the constant in O(e^R). Cauchy's bound at R=log n therefore gives |[z^n]H| <= exp(-n log log n+O(n)).

To truncate the branch contribution, use the h_j Cauchy bound at radius log n around w=0. On |z|=1-1/n we have 1/n<=|w|<=2. The tail in E starting at j=n is bounded there by exp(O(n))(2/log n)^n, with a bounded geometric-series multiplier. The factor |w|^(-b) contributes at most n^b and coefficient extraction costs (1-1/n)^(-n)=O(1). Finite extraction now gives the formula. The ordinary power expansion may be asymptotic only; this estimate does not claim convergence for that basis.

### Why the entire term is not much smaller

For real w>=1, restrict the integral for -H(1-w) to 0<=t<=1/w. Positivity gives -H(1-w)>=C w^-b E(1-w). On the real ray J(w)=integral_0^w (e^u-1)/u du is at least C' e^w/w by restricting u to [w-1,w]. Consequently log log max_(|z|<=R)|H(z)| >= R-O(log R) on the real negative ray z=-R.

If all sufficiently late Taylor coefficients were <=exp(-(1+epsilon)n log log n), choose N=ceil(exp((2R)^(1/(1+epsilon)))). Above N the absolute sum at radius R is bounded by a geometric tail with ratio 1/2, and below N it is at most exp(O(N log R)) since the coefficients are bounded. Taking two logarithms gives O(R^(1/(1+epsilon)))=o(R), a contradiction. Together with the Cauchy upper bound this proves the liminf.

For source vocabulary, the [figurate Pascal/carry card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md) distinguishes the free Pascal chart from the extra state needed at a fold: here the analogous distinction is between the explicit branch ladder and the entire term fixed by the forcing. This is about the optimized integer input bank, not consecutive-prime realization.
