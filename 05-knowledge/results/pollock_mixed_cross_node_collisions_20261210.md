# The mixed Pollock node spikes are mutually exclusive at each good prime

**Proved.** Let \(T,O,I\) be the tetrahedral, octahedral, and icosahedral cubics. No target at any prime \(p>5\) can get a positive contribution from critical neighborhoods of **two different pairs** among \(TO,TI,OI\). This is different from [the joint tangent sign law](https://github.com/eliottcassidy2000/math/commit/0d5794466104c4a917e36b29b4676620abac6e11), which permits several pairs to have split nodes at the same prime. Target locations, not availability of split tangents, force the exclusion.

There are five cross-family collisions of rational critical residues modulo \(p\) at all the primes \(p>5\). Each separates modulo \(p^2\). Here the targets are ordinary \(n\)-coordinates, not shifted critical values.

| p | Critical families | Common n mod p | Their n-addresses mod p² | Tangents in pair order |
|---:|---|---:|---|---|
| 83 | TO, TI | 29 | 5673, 6752 | nonsplit, split |
| 83 | TO, TI | 73 | 1650, 2729 | split, nonsplit |
| 947 | TO, TI | 858 | 362612, 593680 | nonsplit, split |
| 1163 | TO, TI | 1075 | 490698, 123190 | split, nonsplit |
| 2281 | TO, OI | 165 | 2203611, 3747848 | split, split |

## Exact collision screen

In depressed coordinates the cubics are \((x^3-x)/6\), \((2x^3+x)/3\), and \((5/2)x^3+x/6+4/27\). For \(Ax^3+Bx+c\) the squared centered critical value is \(-4B^3/(27A)\). In the scaled target \(w=27n\), the three critical-value squares become \(3,-6,-1/5\), and the shifts are \(0,0,4\). Consequently the three quartic critical-target polynomials in \(w\) are
\[
\begin{aligned}
 f_{TO}&=w^4+6w^2+81,\\
 f_{TI}&=25(w-4)^4-140(w-4)^2+256,\\
 f_{OI}&=25(w-4)^4+310(w-4)^2+841.
\end{aligned}
\]
This uses \(((w-\mathrm{shift})^2-s-t)^2-4st\) for the sum of the two signed square roots. The pairwise resultants factor as
\[
\begin{array}{ll}
(TO,TI):&3^6\,7^4\,83^2\,947\,1163,\\
(TO,OI):&2^{22}\,3^8\,23^2\,2281,\\
(TI,OI):&3^8\,5^{12}\,17^2\,113^2.
\end{array}
\]
The [exact replay](../../04-computation/experiments/pollock_mixed_cross_node_collisions_20261210.js) checks the Sylvester determinants by fraction-free elimination and tests all residues at the eight candidate primes above 5. Primes \(7,17,23,113\) have no rational cross-collision. All five common residues listed arise from simple roots, and one Hensel digit gives the two different addresses. In reconstructing the node, for \(t=w-\mathrm{shift}\) and squared values \(s_1,s_2\), its signed first value is \((t^2+s_1-s_2)/(2t)\). The second is the remainder; their ratios to the depressed derivative inputs are \(18B_i\), so the tangent of the pair has square class \(-A_i A_jx_ix_j\). This checks the last column independently of the resultant. At 29 the only merging addresses lie **within** \(OI\); there is no cross-collision since none of the resultants contains 29. Consult [the exact split shell](https://github.com/eliottcassidy2000/math/commit/35b0cdb196cbf8c54410c7430b28028cf4445eb2/05-knowledge/results/gauss_pollock_29adic_split_binary_shell_20261210.md) for that internal merger.

The known [split and unramified-norm node laws](https://github.com/eliottcassidy2000/math/commit/95e78cc696b77540aac5582d0086b6d1600e7622/05-knowledge/results/shannon_pollock_mixed_node_all_depth_20261210.md) require depth at least two for positive excess. At most one of the three mixed banks has such an address for any given \(n\) and \(p>5\), proving the assertion. In particular even the split–split collision at 2281 cannot deliver two spikes to the same target.

## Correlation on the common Haar target

Let \(X_{i,p}\) be the total nonnegative node contribution for bank \(i\), **excluding** its smooth baseline. At a Haar-uniform \(n\in\mathbb Z_p\), a single rational node, whether split or nonsplit, has mean \(1/p^2\). In the split case this is \((1-1/p)\sum_{j\ge2}p^{-j}\); in the nonsplit case it is \((1+1/p)\sum_{j\ge1}(1-1/p)p^{-2j}\). Thus \(\mu_{i,p}=N_{i,p}/p^2\) where \(N_{i,p}\) counts its rational nodes (as points, not distinct target residues). The within-\(OI\) double address at 29 changes no linear mean. Exact critical singletons have Haar measure zero. For distinct mixed banks
\[
            \operatorname{Cov}(X_{i,p},X_{j,p})
                         =-\mu_{i,p}\mu_{j,p}.
\]
In particular simultaneous split availability does not imply positive correlation on the same target.

For a product Haar address over \(p>5\), set \(Z_i=\prod_p(1+X_{i,p})\). The products are finite almost surely, since the sum of their expected increments converges. For any subset \(J\) of the three banks, monotone convergence and local exclusivity give the exact formula
\[
      \mathbb E\prod_{i\in J}Z_i=\prod_{p>5}\left(1+\sum_{i\in J}\mu_{i,p}\right).
\]
For two distinct banks this is strictly below the product of the means whenever they are both available at some prime, for example 83 for \(TO,TI\). All three banks' means are finite. This concerns Haar node increments, not the full singular series or an equidistribution theorem for products on ordinary integer targets.

The [unmarked cross-ratio archive](https://github.com/eliottcassidy2000/math/commit/9709d39a9e41cfb119436348c8a1205d2e9c48a4) suggested testing simultaneous collisions, the [two-hole Newton archive](https://github.com/eliottcassidy2000/math/commit/1f14c86a0b34b1ef22070d010477cc902409466d) suggested following their first separating digit, and the [cusp passport](https://github.com/eliottcassidy2000/math/commit/d0208173b2151392083608845a4870e8ef4ca408) suggested retaining the two actual local addresses. The computation is local and makes no claim about positive-index integer Pollock representations.
