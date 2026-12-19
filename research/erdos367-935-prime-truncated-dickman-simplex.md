# The Dickman simplex for a prime-truncated powerful window

Fix distinct integer offsets a_1,...,a_k and an integer r>=2. In the Haar CRT model, retain only primes p<=Y and put
B_i=prod_{p<=Y, v_p(n+a_i)>=r} p^{v_p(n+a_i)}, B=prod_i B_i.
The sample model chooses an integer n uniformly in [X,2X]. These are sitewise marks, not the powerful part of the product of shifts. Let beta=(r-1)/r, z=T^{1/r}, and suppose T,Y->infinity with log z/log Y->u in (0,infinity). Write rho for the Dickman function, zero on the negative ray, and rho^{*k} for additive convolution. Then
```
Pr(B>T) ~ H(beta)/(r-1) T^(-beta) (log Y)^(k-1) rho^{*k}(u).
```
Here, with E_p the sum of retained exponents at p in the *untruncated* Haar model,
```
H(beta) = prod_p (1-1/p)^k E[p^(beta E_p)] > 0.
```
The formula, including its logarithmic power and constant, holds for the sample law if Y=X^theta, T=X^a and fixed a,theta>0 satisfy a+theta<1. It prices the deliberate cutoff, not the original untruncated event.

More precisely, conditional on B>T, the vector S_i=log B_i/(r log Y) tends to the law on sum S_i=u with density proportional to prod_i rho(S_i) in coordinates S_1,...,S_{k-1}. For k=1 this is point mass at u. The overshoot B/T tends to an independent Pareto law of index beta (survival w^(-beta) for w>=1). In particular for u<=1 the limiting shares are uniform on the simplex; for k>=2 and u>1 they are not just a record of which sites are occupied. The limiting ratio to the full tail is (k-1)! rho^{*k}(u)/u^(k-1). For two sites and 1<=u<=2 the numerator rho*rho equals u-2(u log u-u+1).

## Proof

Use componentwise multiplicative convolution of signed measures on N^k. Let P_p be the local law of the marked powers. In coordinate i write d(p^r,i) for the atom with p^r there and 1 elsewhere. Set
```
h_p = P_p * prod_i (delta_1 - p^(-r) d(p^r,i)).
```
For p exceeding the offset diameter and k, marks at distinct sites are mutually exclusive. The unmarked atom has mass 1-k/p^r, and a sole mark p^e, e>=r, at any named site has probability (1-1/p)p^(-e). In the weighted absolute norm ||mu||_beta=sum_b |mu(b)| (prod_i b_i)^beta, the p^r terms of order p^-1 cancel; subsequent exponents cost O(p^(-1-1/r)), and products of two carrier terms cost O(p^-2). Thus ||h_p-delta_1||_beta=O(p^(-1-1/r)). At the remaining finitely many primes the moment exists because at most one marked exponent can exceed max_{i!=j} v_p(a_i-a_j). The h_p convolution product converges absolutely in this norm, and its beta moment is H(beta), strictly positive since each local moment is positive and the Euler correction is summable.

For fixed Y the joint law is exactly h_{<=Y} times k copies of the smooth carrier assigning mass n^(-r) to n^r for Y-smooth n. The h_{<=Y} converge in the weighted norm and their mass cannot escape at this tilt. It remains to handle the carrier. For continuous bounded g of the marked log coordinates, the tail of k independent carriers (unnormalized) at z^r is asymptotic in the following unnormalized sense:
```
z^(r-1)/(log Y)^(k-1) *
 sum_{all n_i Y-smooth, prod n_i>z} g(log n_i/log Y) prod n_i^(-r)
  -> 1/(r-1) *
     integral_{s_i>=0, sum_{i<k} s_i<=u}
       g(s_1,...,s_{k-1},u-sum_{i<k}s_i) prod_i rho(s_i) ds_1...ds_{k-1}.
```
To see this, fix P=prod_{i<k} n_i. If log(z/P)/log Y is bounded in a compact subinterval of (0,infinity), partial summation of the fixed-parameter Dickman counting theorem gives last-coordinate tail (z/P)^(1-r) rho(log(z/P)/log Y)/(r-1), uniformly with relative o(1). The last coordinate concentrates on that threshold on the logarithmic scale: the unconditional bound for n_k>Y^delta z/P is smaller by O(Y^(-delta(r-1))). The remaining coordinate weights become n_i^-1. Normalized by log Y, the smooth harmonic sum has weak limit rho(s) ds on bounded log intervals by the same counting theorem and partial summation. The last coordinate near log zero is handled by the unrestricted last-coordinate bound O((z/P)^(1-r)) for P<=z, and the weak limit gives arbitrarily small mass to the strip approaching sum_{i<k} s_i=u. For P>z, when k>=2 the entire last-coordinate sum is bounded and the unrestricted (k-1)-fold product tail contributes only O(z^(1-r)(1+log z)^(k-2)). The elementary unrestricted bound for j carriers is O_j(v^(1-r)(1+log v)^(j-1)) for prod n_i>v>=1, by induction summing 1/n or by partial summation from sum_{n<=v} d_j(n)<<v(1+log v)^(j-1). For k=1 only the last-coordinate estimate is needed.

A fixed correction atom b shifts each log coordinate by log b_i/(r log Y) and changes z by the fixed factor (prod b_i)^(-1/r); its only leading contribution is the factor (prod b_i)^beta. For all b with prod b_i<=T, the unrestricted tail bound after normalization is O((prod b_i)^beta) since log T/log Y stays bounded. For prod b_i>T, the constant unrestricted total carrier mass gives the same bound. Thus weighted-norm convergence and a finite-atom truncation pass the marked limit through the signed correction. Replacing T by wT with fixed w>=1 leaves u unchanged and multiplies the main term by w^(-beta); the joint limits against every bounded continuous g give independence of the overshoot. For the full model replace rho by 1, since the corresponding harmonic and counting laws are unrestricted, and obtain the displayed ratio. For k=2 and u<=2 at most one integration coordinate exceeds 1; integrate rho(t)=1-log t on [1,2].

Finally Gauss's prime-truncated total variation error is O(X^(-beta(1-theta)+epsilon)). Under a+theta<1 it is o(T^-beta (log Y)^(k-1)), so all the limits above survive conditioning in the finite sample.

## Exact recurrence and sharp smoothness at every cutoff knot

Write f= rho^{*k}, extended by zero to u<0. The ordinary Dickman equation has the distributional form (u rho)'=rho-rho(u-1): the jump of rho at zero contributes nothing after multiplication by u. Multiplication by u on a convolution distributes across the k factors. Consequently
```
(u f)'=k(f(u)-f(u-1)),    u f'=(k-1)f-k f(u-1)  (u>0).
```
The initial interval is f(u)=u^(k-1)/(k-1)! for 0<u<=1. This scalar recursion computes the normalization on successive intervals, without simplex quadrature.

At every integer m>=0 the first unequal one-sided derivative of f is of order k+m-1. Its right-minus-left jump is (-k)^m/m!. At zero this is the initial polynomial versus zero. On each successive interval f is real analytic by the first-order equation; at m>=1 the forcing f(u-1) has first derivative mismatch of order k+m-2 by induction. The integral form of the first-order equation makes f continuous at m; differentiating the equation from each side makes all derivatives through order k+m-2 match. At the next order the jump is -k/m times the jump at m-1. This detects exactly when a new smoothness threshold enters. For the retained fraction R_k=(k-1)! f/u^(k-1), the first drop at u=1 is
```
R_k(1+h)=1-h^k+O_k(h^(k+1))  (h down to 0).
```
In particular a long window is insensitive through increasingly high order at the first cutoff knot, despite retaining a nonuniform marked share law above it.

## References and next test

- [Gauss's truncated box transfer](https://github.com/eliottcassidy2000/math/blob/8636b4e617feb659bc69c036740fb369f80d141b/research/gauss-erdos-higher-powerful-and-smooth-window-box-rates.md)
- [Euler's fixed-cutoff cover exponent](https://github.com/eliottcassidy2000/math/blob/3a5d451da5d07516d840bfe31c72bbc6aa492d9d/research/erdos-powerful-prime-truncated-tail-same-cover-exponent.md)
- [Shannon's full-law cover face and logarithmic power](https://github.com/eliottcassidy2000/math/blob/d8426e9931ab0e07f323417887aaf05d502e3a34/research/erdos367-935-fractional-cover-optimal-face-log-power.md)
- [Hardy's untruncated polynomial](https://github.com/eliottcassidy2000/math/blob/614118d82084b5f832c8960672f98063c6993d6b/research/hardy-erdos367-935-powerful-tail-full-log-polynomial.md)
- Standard input: fixed-parameter Dickman theorem, as in [Hildebrand–Tenenbaum, equation (1.1) and Theorem 1.1](https://jtnb.centre-mersenne.org/article/JTNB_1993__5_2_411_0.pdf).

For overlapping windows, the simplex becomes the optimal cover face. Positive-dimensional tangent directions and bounded-distance inequality slacks must be kept separately; the latter interact with inactive sites, so the single-window argument alone does not determine the overlap constant or any pointwise maxima.
