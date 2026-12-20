# Exact adaptive recovery without a marked complement, in every codimension

[The marked-complement theorem](https://github.com/eliottcassidy2000/math/blob/7698542b9bf8f18806ca24a44ab440091f62c65d/research/gauss-witt-height-codimension-reading-budget.md) costs (d-r)(p^r-1) individual element tests for a height kernel of codimension r, and the [unmarked hyperplane result](https://github.com/eliottcassidy2000/math/blob/64b50cc11aa13207195c83769f89dc32420332db/research/littlewood-witt-height-hyperplane-exact-reading-budget.md) found one extra query at r=1. Without any marked complement, the exact deterministic adaptive budget for an unknown n-dimensional K in V=F_p^(n+r), n,r>=1, is
```
n(p^r - 1) + (p^r - 1)/(p - 1).
```
In the extremes n=0 or r=0 the kernel is known without a query. The result prices exact error-free yes/no membership queries. No fixed-bank equality is claimed in the unmarked case. All kernels in this game arise by choosing a marking of G[p] in G=(Z/p²)^n plus (Z/p)^r. This is finite local information, not a global shtuka construction.

## Upper bound: build the complement as needed

Process basis vectors of V. Maintain a transverse space W of dimension j, together with the images of processed basis vectors in V/K represented by W. For a new vector e, query e-w for each w in W. If one succeeds, it gives the image of e. If all p^j fail and j<r, add e to W. If j=r, the quotient image is guaranteed to lie in W, so omit one candidate and infer it if all other tests fail. The r successful extensions cost 1+p+...+p^(r-1). There are n other coordinates to learn, each costing at most p^r-1, including early successful queries at dimension j<r because p^j<=p^r-1. The resulting quotient map determines K.

## Lower bound: split the no-answers by projective direction

An adversary answers no whenever some surviving kernel avoids the queried element, and yes otherwise. The yes answers give no new information. When the algorithm terminates, every other n-space must meet a queried no-element, and the surviving n-space K_0 meets none. Scale duplicates do not help. For each of the (p^r-1)/(p-1) lines in V/K_0, its inverse image U has dimension n+1. Every n-space in U besides K_0 is a competing kernel. All the no-elements capable of killing these competitors project to this same line, so the bills for different lines are disjoint.

Fix one such U. Choose a vector outside K_0 in U and normalize each queried projective point of U outside K_0 to have that coordinate 1. The resulting points in the affine chart F_p^n must meet every affine hyperplane: those hyperplanes are exactly the slices of the competing n-spaces in U. Here is a self-contained bound for this affine blocking problem. If S meets every affine hyperplane, the polynomial
```
P(T,Y) = product over x in S of (T + x dot Y)
```
represents zero at every (T,Y) with Y nonzero, since the affine hyperplane x dot Y = -T has a point of S. At Y=0 it represents T^m with m=|S|>0. Thus its unique representation with individual degrees at most p-1 is T^h times the point indicator of Y=0, where h is the representative of m mod (p-1) in {1,...,p-1}. This reduced polynomial has total degree h+n(p-1), and reduction by X^p=X never increases degree. Hence m>=1+n(p-1). Multiplying by the number of projective directions gives the claimed lower bound and matches the algorithm.

The complement overhead depends only on r, not n. In the dual codimension-one restriction inside each inverse image U, the old one-query overhead occurs once per projective direction; a shared no-read cannot pay two of those bills.
