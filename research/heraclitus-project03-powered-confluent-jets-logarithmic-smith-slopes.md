# Project 03: powered jets of repeated roots have eventual exact Smith slopes

This continues the [simple-root precision law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/be04b246e89bcce6c1f2e285798db97936e33953/sources/heraclitus-project03-powered-root-exact-smith-precision.md) into the case of polynomial coefficients on a repeated characteristic root.

**Pinned source crosswalk.** The [reading edition at ec7d4a30, Skolem guide](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/SkolemPositivity.md) traces the same two edges: [M35734:88–123](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M35734.lean#L88-L123) substitutes the affine progression into each polynomial before grouping its powered root. [M97048:9–13](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M97048.lean#L9-L13) calls the initial-vanishing result with a count equal to the sum of degree-plus-one. Below the jets retain each such multiplicity. This is an independent local comparison, not an interpretation that the Lean theorem uses p-adic sampling.

Fix odd p, distinct alpha_i in 1+p Z_p, and positive multiplicities m_i of sum s. Work in the Hasse-jet coefficient lattice: basis sequences are
```
n ↦ [U^j] (alpha_i+U)^n = binom(n,j) alpha_i^(n−j),   0<=j<m_i.
```
For p=2 the same statements hold with roots in 1+4 Z_2. Let V_e sample these sequences at n=0,p^e,...,(s−1)p^e, with no change to the original coefficient lattice. Then:

1. The determinant valuation grows exactly by e·binom(s,2) for every e>=0.
2. For sufficiently large e, the k-th Smith depth (k=1,...,s) is exactly
```
(k−1)e + delta_k−delta_(k−1),   delta_0=0,
```
where delta_k is the least valuation of a k-minor among the first k rows of the fixed logarithmic jet matrix
```
L_{r,(i,j)} = [U^j] (log(alpha_i+U))^r,  r=0,...,s−1.
```
Thus the leading slopes are exactly those of the simple case, but the offsets need not equal the original Smith depths. The formula gives the exact eventual excess precision for uniform coefficient recovery by taking k=s.

## Hasse determinant and logarithmic normalization

For the determinant, compose the polynomial samples X^r with X↦X^(p^e). The jet change matrix at node alpha_i into the jets at alpha_i^(p^e) is triangular with diagonal (p^e alpha_i^(p^e−1))^j. Its determinant contributes e·binom(m_i,2). The standard confluent Vandermonde for divided derivatives has determinant prod_(i<j)(beta_j−beta_i)^(m_i m_j), where beta_i=alpha_i^(p^e). For example this follows by using the monic Newton basis ordered by node with repeats; successive jet evaluations at previously processed slots vanish, and the diagonal at the j-th visit to a node is the product of differences from the earlier other-node slots. Each difference gains exactly e by the p-adic power valuation on the specified units. Summing the within-mode and between-mode contributions gives e·binom(s,2).

For the invariant factors, apply the unimodular binomial row operation replacing X^(rp^e) by (X^(p^e)−1)^r. Then write the matrix as diag(p^(er)) C_e, where C_e records jets of ((X^(p^e)−1)/p^e)^r. On any fixed finite jet index, C_e tends to L over Q_p: at a given alpha in the stated disk, alpha^(p^e)=exp(p^e log alpha), and the nonconstant coefficient of order j of ((alpha+U)^(p^e)−1)/p^e converges to (-1)^(j−1) alpha^(−j)/j. This follows directly by expanding the finite product binom(p^e,j)/p^e. The logarithmic jet matrix is invertible because the log alpha_i are distinct and the change of jets under log has invertible linear coefficient 1/alpha_i. Its first k rows have rank k.

Now among first-k-row minors of C_e the minimum valuation eventually equals delta_k, by convergence and at least one nonzero limiting minor. All other k-row subsets pay at least one more multiple of e in the row scaling, and the corresponding finitely many C_e minors are uniformly bounded below in valuation. Therefore the k-th determinantal divisor of V_e eventually has valuation e·binom(k,2)+delta_k. Subtraction gives all invariant factors, with no assumption that the changes of basis are integral at the logarithmic limit itself.

## Explicit comparison

At p=3, nodes 1,4 of multiplicities 4,1 give the following exact Smith depths:
```
e=0  (0,0,0,0,4)
e=1  (0,0,2,4,8)
e=2  (0,1,4,7,12)
e=3  (0,2,6,10,16)
e=4  (0,3,8,13,20)
```
In particular the exact simple-root recipe “original Smith depths plus indexed e” fails already at e=1. The determinant rule still holds in every row. The numerical values were obtained over the integers from the sample matrix; the slope proof does not depend on experimental stabilization. This separates scaled derivatives, within-prime precision, and the unrecovered global Frobenius comparison.
