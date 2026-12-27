# A conditional Gaussian law for the fixed anti-converse score norm

Fix an anti-converse involution of n labels with m=floor(n/2) paired representatives and e=n−2m fixed labels. Draw uniformly among tournaments satisfying it. Write k=n−1 and S for the sum of squared signed scores on all n labels. Then
```
E[S]=2mk,
Var(S)=8[m k²−m(1+e)−4m(m−1)],
κ₃(S)=64[m k³−3k(m(1+e)+4m(m−1))+2(m(1+e)+8m(m−1))].
```
For n→∞, the standardized S is within O(n^−1/2) in Kolmogorov distance of the standard normal, and its standardized third cumulant is (4+o(1))/sqrt(n). More strongly the same normal approximation holds conditionally, uniformly in the auxiliary tournament below, with the conditional variance. This controls the physical-edge wedge of normalized Hamilton counts, not the higher Walsh terms or the variance of H itself.

## The hidden auxiliary tournament

The two independent signs x,y joining representative pairs i,j give joint contributions (x+y,x−y), up to fixed orientation conventions. Their four equiprobable values are (±2,0) and (0,±2). Thus each pair independently first selects the endpoint receiving a contribution, then assigns its fair sign independently of that selection. Orient an auxiliary edge toward the selected endpoint (or use the opposite convention so the selected counts are outdegrees), and let D_i be the number of selections of i. The auxiliary tournament is uniform. Conditional on its entire edge table the representative scores s_i are independent: s_i is the sum of D_i fair signs of size 2 and q=1+e fair signs of size 1. The latter are the paired internal edge and the optional fixed-label edge. The other n−m scores are their negatives and the optional zero. Hence S=2Σ s_i².

Put V_i=4D_i+q. The conditional expectation of Σs_i² is ΣV_i=mk, deterministic. Its conditional variance is
```
σ_D²=Σ_i [2V_i²−2(16D_i+q)]
     = deterministic term + 32 Σ_i (D_i−(m−1)/2)².
```
This uses the fourth moment of a sum of independent symmetric signs. Jensen's inequality and ΣD_i=m(m−1)/2 give σ_D²≥c n³ for all configurations and large n; also σ_D²≤C n³. The sixth moment of each s_i is ≤C V_i³≤C n³ by expansion into even multiplicities. Thus the sum of third absolute moments of the centered squares is O(n⁴), uniformly. The usual [independent-sum Berry–Esseen bound](https://sites.stat.washington.edu/jaw/COURSES/520s/523/HO.523.20/CGS-Chapter3.pdf) gives the claimed conditional error.

The mixing of centered normal laws costs only O(n^−3) Kolmogorov error. Indeed the uniform tournament auxiliary signed scores 2D_i−(m−1) have squared-score covariance zero across i≠j: after conditioning on their one shared fair sign, the two scores depend on disjoint remaining signs and both conditional means of the squares are constant. Their square variances are 2(m−1)(m−2), giving Var(Σ (D_i−(m−1)/2)²)=m(m−1)(m−2)/8. It follows that Var(σ_D²/Eσ_D²)=O(n^−3). This ratio belongs to a fixed compact positive interval. Taylor expansion of the centered normal CDF Φ(x/sqrt(v)) at v=1 has a uniformly bounded second derivative on that interval, for all real x. The linear term averages to zero. This shows the unconditional claim without losing the conditional Berry–Esseen rate.

## Exact cumulants from the marked score matrix

Write the representative vector as MZ for independent orbit signs Z, and P=MᵀM, D=diag(P), B=P−D. Distinct rows of M are orthogonal (the two shared columns cancel), and each row has square norm k, so P²=kP. There are m(1+e) columns of square norm one and m(m−1) of square norm two. Then S−E[S]=2ZᵀBZ. The second centered moment is 8 tr(B²); the third is 64 tr(B³), by expanding the products of edge monomials. In the cubic expectation only triangles in the zero-diagonal coefficient matrix can survive. In particular
```
tr(B³)=m k³−3k tr(D²)+2tr(D³).
```
This yields the displayed quantities. For the wedge 1−S/[n(n−1)] the leading standardized skew is the negative of the above.

Direct sign enumeration through n=8 checked the moment formulas on 70,230 boards. In particular at n=8 the exact variance and third centered moment are 1152 and 30720.
