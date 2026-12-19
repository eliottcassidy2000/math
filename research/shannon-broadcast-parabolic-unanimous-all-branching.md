# Unanimous boundary penalty at arbitrary branching: a telescoping normal form

Let G=d phi be the full-boundary log-likelihood map for a strictly positive homogeneous binary broadcast channel with lambda>0, where phi is the one-edge map and d≥2. Suppose its unanimous endpoint orbit approaches an attracting neutral fixed point s from one side, and in the oriented distance coordinate x>0 the map is x -> x-a x^r+O(x^(r+1)), a>0, r≥2. Leave one target leaf unread, and read all the other leaves with the same unanimous sign.

The actual conditional next-read total variation is
```
(C+o(1)) d^(-n) n^(-r/(r-1)),
```
for a finite constant C>0. This refines and generalizes the binary powers in the independent [Hadamard](https://github.com/eliottcassidy2000/math/blob/5f6020a93e412c26f450c91761c4e97780facb2d/research/hadamard-broadcast-critical-extreme-punctured-boundary.md) and [Littlewood](https://github.com/eliottcassidy2000/math/blob/a3ab4b614371f9e4c2d411a6d900d869e7fdddf1/research/littlewood-broadcast-double-root-unanimous-polynomial-penalty.md) results. It is about the specific unanimous history, not the optimum over histories or its probability.

Write T_h for the full orbit, U_h for the punctured spine field, with U_0=0. At each h≥1,
```
U_(h+1)=phi(U_h)+(d-1)phi(T_h),   T_(h+1)=d phi(T_h).
```
Their difference is O(rho^h), since the common side terms cancel and max phi'=rho<1. Also log(phi') is 1-Lipschitz. Therefore the ratio of the punctured to full derivative products from h=1 converges to a positive constant. The h=0 actual edge contributes a fixed factor lambda.

For the full orbit let x_h=|T_h-s|. Comparing consecutive x_h^(-(r-1)) shows x_h ~ [(r-1)a h]^(-1/(r-1)). To get the exact constant rather than comparability, subtract the log of a telescoping product:
```
log G'(T_h) - r log(x_(h+1)/x_h) = O(x_h^r).
```
Indeed both terms are -ra x_h^(r-1)+O(x_h^r), by differentiating the analytic normal form and expanding log(1+u). The residual sum converges since r/(r-1)>1. Thus the product of G' divided by x_n^r tends to a positive constant. Each phi'=G'/d contributes the factor d^(-1).

For asymmetric homogeneous positive channels, [Euler's tangency](https://github.com/eliottcassidy2000/math/blob/c46f66e43d45bb8867ec3b1e8cfd93a6bbd57de3/research/euler-physical-broadcast-tilt-is-all-or-nothing.md) occurs strictly beyond the peak of phi' on the selected side, so G'' there is nonzero and r=2. At symmetric criticality d lambda=1, phi is odd with a nonzero cubic coefficient (phi(t)=2 atanh(lambda tanh(t/2))), so r=3. The same n^-2 and n^-3/2 powers therefore hold for all allowable branching factors, with exponential base 1/d. The [tuned mesh history](https://github.com/eliottcassidy2000/math/blob/d283257dfcc3a36dbd3a480a8d93b5a65b9eced0/research/shannon-broadcast-attainable-interior-optimal-tilts.md) may use a different limit and has no such tangency penalty.
