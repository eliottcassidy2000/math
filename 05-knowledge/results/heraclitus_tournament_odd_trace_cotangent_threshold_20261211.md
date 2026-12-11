# The exact roots improve the clean odd-trace threshold by almost a factor of ten

Builds on [the uniform square-root-length odd-trace theorem](https://github.com/eliottcassidy2000/math/commit/23815e84542e6d632cd81af6148702737b8372fe), which used (n\ge4m^2) for length (2m+1), and the [original Paley spectral archive](https://github.com/eliottcassidy2000/math/commit/6cf41740500c7102a24173d472b94c2c19880d92), which suggests using the eigenvalue phase itself instead of bounding the polynomial coefficient by coefficient. This is for clean closed walks, not simple cycles or independently flipped arcs.

**Result.** For (m\ge2), put (R_m=\cot^2(\pi/(2m+1))). Among regular order-(n) tournaments for which there exists a doubly regular tournament, if (n\ge R_m) then doubly regular tournaments strictly minimize (\operatorname{tr}(A^{2m+1})) for odd (m), and strictly maximize it for even (m), against every non-doubly-regular competitor. Since (R_m\sim 4m^2/\pi^2), the guaranteed range of lengths at a given (n) grows by a factor asymptotic to π. The leading constant (4/\pi^2) is asymptotically best possible for an argument using only a supporting tangent and the mean of the squared eigenvalues.

## Exact factorization and tangent

Let (D=A-A^\top) and put (x\ge0) for the squared magnitude of a skew eigenvalue of (D) off the all-ones line. On that line's complement, (2A=D-I); the mean of the (n-1) multiset of (x)'s is (n) by (\operatorname{tr}(DD^\top)=n(n-1)). The varying part of the trace is ((-1)^{m+1}2^{-(2m+1)}\sum g_m(x)), where
```
g_m(x) = Im((sqrt(x)+i)^(2m+1))
       = (2m+1) product_{j=1}^m (x-r_j),
r_j    = cot²(jπ/(2m+1)).
```
The factorization follows by taking the argument (\arctan(1/\sqrt x)) and checking degree and leading coefficient. The top root is (R_m=r_1), and (r_2<R_m/4): (\cot(2\alpha)=(\cot\alpha-\tan\alpha)/2<\cot\alpha/2) for (\alpha=\pi/(2m+1)\), where (2\alpha<\pi/2).

Write (g_m(x)=(x-R_m)P(x)). On (0\le x<R_m) all the lower roots (r_j<R_m/2) give |(x-r_j)|(<R_m-r_j); hence (P(x)<P(R_m)). Multiplying by (x-R_m<0) gives (g_m(x)>g_m'(R_m)(x-R_m)). On (x\ge R_m) the polynomial has strictly positive second derivative: translate by (R_m) in the product to get nonnegative coefficients and a positive quadratic coefficient. Thus the tangent at (R_m) is globally supporting on [0,∞), strictly off its contact. So is the tangent at every (n>R_m): on the left of (R_m) the latter tangent is strictly below the tangent at (R_m) by convexity on the right, and on [(R_m),∞) strict convexity applies directly.

Average the tangent inequality at the mean (n). Equality holds precisely when all squared magnitudes are (n), which is (DD^\top=nI-J). For a regular tournament this is equivalent to common outneighbor count ((n-3)/4) for each pair, i.e. double regularity. The factor ((-1)^{m+1}) gives the two directions. Length three is excluded because its clean trace is constant on all regular tournaments.

## Why this leading constant is sharp for the mean-only method

Fix (c\) with (1/\pi^2<c<4/\pi^2) and take (n_m/m^2\to c) (rounding if desired). The argument of (\sqrt{n_m}+i) multiplied by (2m) tends to (2/\sqrt c\in(\pi,2\pi)), and its modulus correction after division by the corresponding power of \(\sqrt{n_m}\) tends to 1. Differentiating the complex representation and evaluating at zero gives
```
[g_m(0) - g_m(n_m) + n_m g_m'(n_m)] /
     [m n_m^(m+1/2)]  →  sin(2/sqrt(c)) < 0.
```
So the tangent fails already at the left endpoint. The mean-only extremal inequality itself fails on nonnegative distributions: place a sufficiently small probability ε at 0 and the rest at (n_m/(1-\varepsilon)); the derivative of its mean (g_m)-value at ε=0 is exactly the negative expression in brackets. This does **not** realize a tournament competitor, and does not rule out lower thresholds from graph-specific spectral restrictions.
