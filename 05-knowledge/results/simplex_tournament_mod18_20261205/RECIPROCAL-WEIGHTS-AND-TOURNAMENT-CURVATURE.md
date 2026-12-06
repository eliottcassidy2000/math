# Reciprocal weights, oriented relation, and tournament curvature

Continues [the four arithmetic readouts](FOUR-LAWS-ADDITIVE-SIEVE-TRANSFERS.md), [sine/cosine sheets](STAIRCASE-SINE-COSINE-FRACTIONS.md), [the two-child Hamiltonian reciprocity rectangle](../prime_quotient_reciprocity_squares_20261201/README.md), [the marked-arc Hessian](../moore_tournament_arc_response_20261201/README.md), [the pointing derivative](../tournament_pointing_derivative_20261202/README.md), and [path-indexed second moments](../spanning_switch_second_moment_geometry_20261205/README.md).

## 1. A sign can survive exact reciprocal magnitudes

At odd prime p put w=1−1/p. The p-unit gate has mean w and the p-divisor-count weight has mean w^(-1), exactly, in the local valuation model. A positive reciprocal pair alone knows nothing about Legendre symbols. But it can be lifted to an oriented comparison as follows.

Separate the nonzero entries of the multiplication table into pairs {±1},...,{±h}, h=(p−1)/2. Multiplication by a unit u acts by a permutation P on the even pair basis. On the odd pair basis it acts by a signed permutation Q with the same underlying P. If the canonical positive representative of pair j is sent to ε_j times the canonical representative of its image, Q has the signs ε_j. Then
```
det(w P) det(w^(-1) Q) = det(P)^2 product_j ε_j = (u/p).
```
The scales cancel because the even and odd nonzero sheets have the **same dimension**. The underlying reorderings cancel because they are the **same permutation**. What survives is the relative orientation, by [Gauss's lemma](https://dms.umontreal.ca/~revealed/Appendix8A.pdf#page=1). This is an exact use of the two arithmetic magnitudes but works for any reciprocal positive scale: the orientation data, not their values, create the symbol. Including the zero coordinate in the even sheet would spoil the equal-dimension cancellation.

For two odd primes p,q use u=q and u=p in the two tables. Their leftover sign is the product of the signs of the two complementary halves of the Eisenstein rectangle. The [earlier two-child construction](../prime_quotient_reciprocity_squares_20261201/README.md) gave an independent tournament implementation: Δ_tΔ_u H/16 is odd on each unit square, and the total can be read from the four corners. The determinant version reads the orientation of a folded multiplication table; the tournament version reads a signed integer mixed gain. The agreement is on the final sign, not a pointwise identification of their operators.

## 2. Relation makes a metric; three signs make a handedness test

For marked tournament arcs let b_e=e_head−e_tail be a signed incidence column. The old triangle Hessian has mixed entries −b_e·b_f; reinsert the diagonal 2 to get its incidence Gram matrix. Forget orientation but keep the line of b_e. Distances between distinct lines, using min(||b_e−b_f||,||b_e+b_f||), are √2 for adjacent supports and 2 for disjoint supports: second differences alone build this two-distance geometry.

The unsigned line geometry makes three edges of a star indistinguishable from three edges of a triangle. Restore the gauge-invariant sign product (b_e·b_f)(b_f·b_g)(b_g·b_e). For a star it is +1, since each sign at the shared endpoint appears twice. For a triangle orient it cyclically and obtain (−1)^3=−1. These are the only underlying ways for three distinct simple edges to pairwise meet. Thus the signed second-order object distinguishes K_(1,3) from K_3, despite their equal unsigned line graphs. Reversing any one marked arc changes two factors, leaving the test invariant. The Gram spectra are respectively {4,1,1} and {3,3,0}; one is a three-dimensional tripod, the other has a linear closure relation. This is the same numerator-versus-orientation distinction as the multiplication determinant, not a proof of quadratic reciprocity by graph distances.

## 3. The exact second-order part of Hamiltonian path count

Fix labels and an arbitrary reference orientation per undirected edge, and put independent signs x_e on the edges of a uniformly random tournament. The Walsh coefficient of a set F in H(T), the count of directed spanning paths, is found by expanding its path indicators. If F is not a disjoint union of paths it never occurs. For a union of nonempty paths, contract each to a block. The two possible traverse directions of a block differ by (−1)^(length of that path). Thus the coefficient is zero unless **every** component has even edge-length. In the latter case, write ε(F) for the product of reference signs along chosen traversals (independent of direction), d=|F|, r=number of components. The exact coefficient is
```
epsilon(F) · 2^r · (n−d)! / 2^(n−1).
```
This is the coefficient-level refinement of the old even-run second-moment calculation. It gives much more than a global sum: it identifies the missing sets individually.

In particular the degree-two projection is supported exactly on two-edge wedges. Its coefficient there is −2(n−2)!/2^(n−1) times b_e·b_f for the reference incidence columns. On the other hand the cyclic triangle count obeys
```
C_3−E C_3 = −(1/4) sum_(e<f) (b_e·b_f) x_e x_f,
```
from outdegrees ((n−1)1−Bx)/2 and C_3=binom(n,3)−sum_v binom(outdeg(v),2). Therefore the exact orthogonal projection is
```
H_[degree 2] = [8(n−2)!/2^(n−1)] (C_3−E C_3).
```
Equivalently the four-corner path-count response, averaged over all other arcs, is this same multiplier times the corresponding triangle response (with the same convention for which endpoints count as settings 0 and 1). Higher even components are real, so this does not assert equality on individual tournaments.

Let μ=n!/2^(n−1). The quadratic component has variance μ²·2(n−2)/(n(n−1)) by counting n binom(n−1,2) wedges. The prior [even-run moment estimate](../tournament_pointing_derivative_20261202/README.md) gives Var(H)=μ²(2/n+O(n^(−3))); consequently the triangle projection accounts for 1−1/n+O(n^(−2)) of Var(H). This quantifies “tournaments are about second derivatives” in a careful ensemble: the ambient random path fluctuations are overwhelmingly wedge fluctuations, not an all-board classification. If another tournament is generated by independently retaining/flipping each arc with edge-sign correlation ρ, then the degree-2m variance terms acquire factors ρ^(2m) exactly, by orthogonality. Each even path packet can be viewed as a marked interaction surviving that noise test.

## 4. Move one Euler gate into an actual prime count

This is an unconditional bridge from the previous wheel factors to actual representations, using the classical [Estermann prime-plus-squarefree method](https://doi.org/10.1112/jlms/s1-6.3.219). Write R_r for the positive integers with no prime power of exponent r dividing them, r≥2. On odd N let C_r(N)=product over odd ℓ not dividing N of (1−1/φ(ℓ^r)). Then, for a≥1 and 2^a up to a fixed power of log N,
```
# { N=p+2^a s : p prime, s in R_r }
= Li(N)/φ(2^a) · (1−2^(−r)) · C_r(N) + O_A(N/(2^a log^A N)),
# { N=2p+s : p prime, s in R_r }
= Li(N/2) · C_r(N) + O_A(N/log^A N).
```
For the first formula expand the r-free indicator by Möbius, imposing p≡N mod 2^a d^r. Use Siegel–Walfisz for d up to a suitably large fixed power of log N, dropping nonunit classes except for at most one prime per d. For larger d the number of possible s divisible by d^r is at most N/(2^a d^r), so the entire tail is O(N/(2^a D^(r−1))). The main-series tail is bounded using φ(2^a)/φ(2^a d^r)≤τ(d)/d^r. The mod-2 term in the main sum comes from φ(2^a)/φ(2^(a+r))=2^(−r). In the second formula s is automatically odd, so include only odd d and use p≡2^(-1)N mod d^r, p<N/2. The tail follows from the count N/(2d^r)+1 up to d≤N^(1/r). This proves the uniform stated errors by choosing the log cut and prime progression error exponent sufficiently large for each A.

For r=2 and a=1, the ratio of the two actual representation counts tends to **3/2** along odd N. Moving the factor 2 is not neutral even after holding every odd-prime local factor fixed. Averaging the first count divided by Li(N) on odd N gives 6/π²: the mean of the odd factor at ℓ is 1−1/ℓ² and the extra 3/4 is the factor at 2. Convergence of the odd products is uniform. More precisely, if A_(ℓ,1) is the previous normalized two-prime wheel factor, the normalized one-prime r-free factor is exactly 1+[(ℓ−1)/(ℓ^r−1)](A_(ℓ,1)−1). The squarefree move damps the contrast by 1/(ℓ+1); it does not erase target-divisibility information. The earlier covariance algebra now applies to normalized **actual** counts on this one-prime slice (e.g. positive at equal targets, negative at shift 2 along the odd rail). No two-prime count is inferred.
