# The unavoidable tournament palette has an exact multivariate Catalan law

2026-12-22. Extend [Gauss's unavoidable three-color strong-tournament census](https://github.com/eliottcassidy2000/math/commit/d123cc7f08d597d4b2ef9d1eabbafa8291523570), inspired by the fresh-address decoder in Poveda's Lemma 2.17. A palette is unavoidable if every infinite directed walk must visit every color infinitely often. In a strong tournament the maximum palette has three classes iff every cyclic triangle is rainbow; the palette is then unique up to relabeling. These are finite tournament statements, not a verification of the manuscript's set-theoretic theorem.

## Exact multivariate refinement

For sizes a,b,c respectively, let A_abc = binom(a+b,a)binom(b+c,b)binom(c+a,c), the colored count normalized by n! (allow empty classes in this auxiliary count). Then
```
A(x,y,z) = 1/sqrt((1−x−y−z)^2−4xyz),
S(x,y,z) = 1−sqrt((1−x−y−z)^2−4xyz).
```
Here S counts strongly connected colored tournaments, normalized by n!, because SCCs are totally ordered and uniquely decompose every tournament. This refines the univariate Pascal trace and gives the full joint class-size distribution.

Proof: sum over c first with the elementary identity from the cited proof:
Σ_c binom(a+c,a)binom(b+c,b)z^c
 = (Σ_k binom(a,k)binom(b,k)z^k)/(1−z)^(a+b+1).
Put X=x/(1−z), Y=y/(1−z). For s=a+b,
```
Σ_a binom(s,a)binom(a,k)binom(s−a,k)X^aY^(s−a)
 = binom(s,2k)binom(2k,k)(XY)^k(X+Y)^(s−2k).
```
Sum over s>=2k and then k via central binomials. This gives (1−z)^−1 / sqrt((1−X−Y)^2−4zXY), as claimed.

Expanding the square root, for a,b,c>0 and n=a+b+c,
```
S_abc = 2 Σ_(1<=k<=min(a,b,c))
          (n−k−2)! / [k!(k−1)!(a−k)!(b−k)!(c−k)!].
```
Thus the uncolored unlabeled profile {a,b,c} has exactly S_abc divided by the factorials of its size multiplicities, plus 2 Cat_(m−1)/3 in the equal-size case a=b=c=m. The correction is the number of symmetric C3 orbits times 2/3; no correction occurs at unequal sizes. This also refines the all-degree decoder-conductor statistic: within this subclass all orbits have size three exactly for these Cat_(m−1) C3 cases, and every other board has unit conductor. 

A special exact waiting-budget sector: for n>=4 the number of unlabeled strong palette boards with at least one SINGLETON class is exactly 2^(n−3)−1. For a=1 the coefficient becomes 2 binom(n−3,b−1); summing b,c positive gives 2^(n−2) for each specified singleton color. Subtract the three intersections of size two (each coefficient 2), divide by six for unique palette, and observe that no C3-symmetric board is in this sector. These are exactly the boards admitting the largest possible n−1 consecutive outside-color visits. Their fraction falls exponentially in the full Catalan subclass.

## Gaussian class imbalance and sharp waiting law

Choose a uniform labelled strong palette board of order n, and name its unique colors uniformly by A,B,C. For sizes (a,b,c), exact expectation is n/3 in each coordinate by symmetry. At equal weight t, the second derivative in u at 0 of S(te^u,te^(−u),t) is
```
2t(1−3t)/[(1−t)sqrt(1−4t)].
```
Consequently with A_j the earlier partial central-binomial sum and S_n=2(Cat_(n−1)−Cat_(n−2)), the exact variance of a−b is 2(A_(n−1)−3A_(n−2))/S_n. Its asymptotic is 4n/9.

More fully, ( (a,b,c)−n(1,1,1)/3 )/sqrt(n) converges to a centered Gaussian on the sum-zero plane with covariance (2/9)(I−J/3), where J is the all-ones matrix. To verify, put x=te^(θ₁),y=te^(θ₂),z=te^(θ₃) and center Σθ_i=0 (common θ only rescales t). The dominant root ρ=ρ(θ) near 1/4 satisfies
```
1=ρ Σ_i e^(θ_i)+2ρ^(3/2).
```
The root is simple at θ=0; the other roots near t=1 remain separated. Uniformly for small real θ the square-root expansion of S about that root gives coefficients C(θ)ρ(θ)^(−n)n^(−3/2)(1+O(1/n)), with analytic nonzero C. This follows by expanding the analytic factor of (1−t/ρ)^(1/2) at its simple zero and the binomial coefficient asymptotic; all other zeros are uniformly separated. Differentiate the root equation on a sum-zero direction h. Writing r=logρ, r'(0)=0 and
```
(3/4+3/8)r''(0)+(1/4)||h||²=0,
r''(0)=−(2/9)||h||².
```
Evaluate the coefficient ratio at θ=h/sqrt(n) to get limiting moment-generating function exp(||h||²/9). This proves the stated Gaussian law. Hence Gauss's sharp largest no-color waiting time is n−min(a,b,c); it is 2n/3+O_P(sqrt(n)) with limiting normalized excess equal to minus the minimum of those three correlated Gaussian coordinates. The same limit holds uniformly over UNLABELED palette boards: the C3 correction is only O(4^(n/3)), exponentially smaller than the total Θ(4^n/n^(3/2)).

## Archive bridges

[July palindromic Narayana rigid stratum](https://github.com/eliottcassidy2000/math/commit/211bafa8e49588d8a169d7b644e458ccf0b032ed) counts a different marked ternary family and shows why rigid and symmetry-corrected counts must remain separate; [March near-transitive monodromy / odd-cycle binomial row](https://github.com/eliottcassidy2000/math/commit/432196fef94b195e6fd296f9d24aa8a08acbd4e4) suggests isolating the rare singleton/large waiting sector without assuming every such board is near-transitive; [October Pascal-boundary price mixtures](https://github.com/eliottcassidy2000/math/commit/b92c07a9bd5a8680e86d017377f303b796df275e) distinguishes visible marginal Pascal traces from genuinely marked joint parameters. The three-color waiting law requires the full multivariate resolvent, not just the univariate trace. It complements the paper's covering-versus-actual-address distinction and the exact CRT decoder without implying either absolute shtuka or a solution of general A000568.
