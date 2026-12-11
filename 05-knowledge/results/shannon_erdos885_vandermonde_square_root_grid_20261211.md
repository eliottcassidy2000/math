# An all-order Vandermonde obstruction for Erdős #885

Builds on Weil's rectangle test and Ramanujan's adjacent-curvature positivity; the addition here is an explicit all-order archimedean determinant bound, with a compatible odd-adic divisor. This is an exclusion criterion, not a construction or resolution. [Problem and quantifiers](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB885%C2%BB/).

Let $x_0<\cdots<x_k$ be $4N_i$ for positive integer targets and $y_0<\cdots<y_k$ be $d_j^2$ for distinct nonnegative factor differences. Write $Q(x,y)=\sqrt{x+y}$, $R=x_0+y_0$, and $V_x=\prod_{i<j}(x_j-x_i)$, similarly $V_y$. Put
`
D_ij = Q(x_i,y_0)+Q(x_0,y_j)-Q(x_i,y_j)-Q(x_0,y_0),  i,j=1,...,k.
`
A common difference grid has every $Q(x_i,y_j)$ integral, with parity $d_j\bmod 2$. Thus all entries of $D$ are multiples of 2. If all differences are even, $Q/2$ is integral with parity $N_i+(d_j/2)^2\bmod2$, so entries of $D$ are multiples of 4. Write $m=2$ or $4$, respectively.

**Determinantal exclusion.** Define $c_n=|\prod_{a=0}^{n-1}(1/2-a)|$ and $K_k=\operatorname{per}[(c_{i+j}/(i!j!))_{i,j=1}^k]$. Then every such grid satisfies
`
m^k ≤ det D ≤ K_k V_x V_y R^(-k(k+1/2)).
`
In particular a necessary condition is
`
diam(x) diam(y) ≥ (m^k/K_k)^(2/[k(k+1)]) R^(2-1/(k+1)).
`
For five by five, the exponent is 9/5 rather than the single-rectangle 3/2. Even using only m=2, the diameter-product coefficient is >1.57 (K_4<0.175); if all d are even it is >2.07. Use the full Vandermonde test instead of the diameter bound if nodes cluster inside the box.

**Proof of strict nonzero.** Adjacent row and column differences, determinant-one operations on the cumulative rectangle matrix D, replace its entries by integrals of $(x+y)^{-3/2}/4$ over the adjacent intervals. This kernel has the positive Laplace measure proportional to $t^{1/2}dt$. For strictly increasing interior points in the row and column intervals, the kernel determinant is strictly positive: expand under the integral, symmetrize to the product of two exponential determinants with $0<t_1<\cdots<t_k$, and divide over the $k!$ identical ordered chambers (equivalently integrate that product on one chamber). Each exponential determinant is nonzero by the exponential-polynomial zero count, proved by dividing out the lowest exponential and using Rolle inductively; their signs agree because the chamber of increasing position vectors is connected. Multilinearity and independent interval integrals now give $\det D>0$. The same argument gives positivity for every adjacent-curvature minor.

**Proof of upper bound.** Keep reference index 0 on each side and convert rows and columns to the Newton divided-difference basis. The transformation has determinant $1/V_x$ and $1/V_y$, respectively: row $i$ takes the divided difference on the prefix $x_0,\ldots,x_i$, and its coefficient at $x_i$ is $\prod_{a<i}(x_i-x_a)^{-1}$. To see this on D, first extend it to indices 0 through k with row/column 0 identically zero; the corresponding restricted triangular transformations have exactly these determinants. For i,j≥1 all separable terms cancel, leaving the negative mixed divided difference of Q. Applying the real mean value theorem for divided differences in sequence bounds each transformed entry by $c_{i+j}R^{1/2-i-j}/(i!j!)$ (differentiate the first divided difference in the other variable). Every product in the determinant then has the same exponent $k/2-2\sum_{i=1}^k i=-k(k+1/2)$. Taking absolute values yields the permanent bound. Near a confluent box, i.e. both diameters $o(R)$, the scaled divided differences converge to the signed derivative matrix. Its absolute determinant is strictly positive: after row/column sign changes and factorial rescalings it is the positive definite moment matrix $[\Gamma(i+j-1/2)]_{i,j=1}^k$. So the power of R is the actual local scale of the determinant, not just a loose estimate.

**Local branch sieve.** For an odd prime p suppose all x are congruent mod p, all y are congruent mod p, and the positive integral roots Q all reduce to the same nonzero residue mod p. Then the integer determinant also contains $p^{v_p(V_xV_y)}$. Indeed the unique branch is $Q(x_0,y_0)(1+(x-x_0+y-y_0)/R)^{1/2}$, convergent on the box with $p$-integral coefficients (binomial coefficients for exponent in $\mathbb Z_p$ are integral by continuity). Divided differences of an integral monomial are complete homogeneous symmetric polynomials in the nodes; the series of divided differences still converges integrally, since a fixed differentiation order removes only finitely many powers of $p$. Thus the Newton-transformed matrix is p-integral. Multiplying these lower-bound factors over any distinct eligible odd primes strengthens the test and does not double count the dyadic factor. The branch hypothesis is essential: positive real square roots need not choose the same p-adic branch.

This tests a proposed five-by-five box without trying to complete all 25 square conditions. It does not exclude widely separated grids.
