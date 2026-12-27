# Hermite hierarchy for odd tournament cycles

Let X_L=(C_L/E C_L−1)/L for the count C_L of simple directed cycles in an unconditioned uniform labelled tournament. For fixed j≥1, take a fixed finite list of odd lengths L≥3j and real weights w_L such that Σ_L w_L L^a=0 for 0≤a≤j−2 (empty condition for j=1). Then
```
n^(3j/2) Σ_L w_L X_L  ->  (2^(j/2)/j!) (Σ_L w_L L^(j-1)) He_j(Z),
```
where He_j is the probabilists' Hermite polynomial and Z is a standard normal. These limits are jointly driven by the same Z for any finite number of such contrasts. In particular weights 1,−2,1 at lengths 9,11,13 give n^(9/2) times the contrast tending to (8 sqrt(2)/3)(Z^3−3Z).

## Isolation by length contrasts

By the [even-path Walsh coefficients](https://github.com/eliottcassidy2000/each-problem/commit/baf09485263ee83e52357e975a968ee9ed05197c), a signed forest with r edges and c components contributes an orientation sign times 2^c(L−r−1)_(c−1)/(n)_(r+c) in X_L, zero outside the admissible range. On r+c≤3j all our chosen lengths are admissible whenever that forest occurs. If c<j these coefficients cancel in the contrast, being polynomial in L of degree c−1. There is no c>j with r+c≤3j, as positive even path lengths give r≥2c. The only c=j case is r=2j, namely j vertex-disjoint wedges. Its coefficient in the contrast is 2^j Σ w_L L^(j−1)/(n)_(3j), by monicity. The other support types have L2 remainder O(n^(-(3j+1)/2)) by Parseval, with lengths and weights fixed.

## Disjoint wedge chaos

Let D_j be the signed sum of unordered sets of j vertex-disjoint wedges, and W=D_1. We show jointly D_j/n^(3j/2) -> 2^(-j/2)He_j(Z)/j!.

First replace independent signs by independent Gaussian edges. For each normalized D_j the sum of squared coefficients containing a particular edge is O(n^(-2)): there are O(n^(3j−2)) such supports. In the coordinate replacement, the polynomial vector of a fixed list of these degrees is affine in that coordinate. The linear coefficients have third absolute moments O(n^(-3)) uniformly in the hybrid product distribution. For clarity, the all-degree bound used here is just the usual multilinear 2-to-4 bound: scaling a single centered symmetric variable of variance 1 and fourth moment at most 3 by 1/sqrt(3) contracts L2 to L4 on affine functions by direct fourth-power expansion. Tensorize by Minkowski, giving ||P||_4≤3^(degree(P)/2)||P||_2. Thus Taylor expansion against a smooth test of the vector, matching first two moments, costs O(n^(-1)) summed over edges. This also gives joint replacement with W.

For Gaussians, the Wick power (W/n^(3/2)) Wick-to-j divided by j! differs from D_j/n^(3j/2) by O_L2(n^(-1/2)). Indeed each disjoint set occurs j! times when ordering the wedge factors, and every other edge multiset uses at most 3j−1 vertices. It has only boundedly many decompositions into j wedges. The resulting products of Gaussian Hermite polynomials, grouped by edge multiset, are orthogonal with norms bounded for fixed j.

Diagonalize the Gaussian quadratic W/n^(3/2) as Σ_i λ_i He_2(g_i) with independent standard normals g_i. If B is the vertex-edge incidence matrix, its quadratic matrix is −(B^T B−2I)/(2n^(3/2)). The eigenvalues λ_i are −(n−2)/(2n^(3/2)) repeated n−1 times and n^(−3/2) on the remaining edge-space. In particular max|λ_i|→0 and 2Σ λ_i²→1/2. In the Wick power after diagonalization, repeated diagonal indices have total squared norm O_j((Σ λ_i^4)(1+Σ λ_i²)^(j−2)) for j≥2, by orthogonality; these vanish. The remaining expression is the elementary symmetric polynomial of degree j in the independent Y_i=λ_i He_2(g_i). Their first power sum tends to Z/sqrt(2) by the ordinary triangular-array CLT; their second tends to 1/2 in L2; and each fixed higher power sum tends to zero in L1. The Newton identities, or the coefficients of exp(zZ/sqrt(2)−z²/4), give the stated joint limit. For j=1 the argument also keeps the Gaussian diagonal subtraction explicit; replacing it by its mean is valid only after rescaling.

Combining the two steps gives the coefficient and all joint limits. This is a fixed-degree hierarchy, not a claim uniform in j, in growing length, or in conditioned tournaments.