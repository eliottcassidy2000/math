# Conditional window counts inside an IID clump

The [joint clump transform](https://github.com/eliottcassidy2000/math/blob/8c656bcd562a352ea52ca91ac88a6ef729b68d0a/research/gilbreath-iid-linear-erasure-joint-clump-pgf.md) counts anchors A and total deficient windows W in the limiting IID clump. It gives a finite positive mixture for W conditional on any exact A=m, not just a numerical differentiation.

Use u=α(1−p), v=(1−α)p, a=(1−α)(1−p), b=αp, r=u/v. Write Y=zT for the joint transform's smaller root. Then
```
Y = z w(v+bY)/(1−aw−u wY);
E[z^A w^W] = (1−r)Y/(1−rY).
```
By formal Lagrange inversion,
```
E[w^W; A=m] =
 (1−r)/m · [x^(m−1)] (1−rx)^(-2)
                  · (w(v+bx)/(1−aw−u wx))^m.
```
Expanding only the denominator containing w shows this is the sum, over j=0,...,m−1, of
```
c_(m,j) · w^(m+j)/(1−aw)^(m+j),
c_(m,j) = (1−r)/m · binom(m+j−1,j) u^j
            · [x^(m−1−j)] (v+bx)^m/(1−rx)^2.
```
All coefficients are positive. Normalize at w=1 to obtain mixing weights proportional to c_(m,j)/(1−a)^(m+j). Given that mixture component j, W is a sum of m+j independent positive geometric variables with success probability 1−a. In particular at m=1 there is only one component: W|A=1 is positive geometric. This does not make A geometric, nor does it imply the general W|A=m is one geometric sum of a fixed length.

The distinction retains both counts of the same cluster: a departing mark is one kind of visit, and an unmarked hold at nonnegative slack is another. The formula is for synthetic stationary IID windows only, not actual prime gaps.
