# The additive constant in the #25 pair-guard price

Extend [the sharp leading logarithmic price for triple packets](https://github.com/eliottcassidy2000/math/commit/8a89c56d948395f8bdcdd58fca90a31a1a5fba4c). The optimal transition is not a hard cutoff between guarded and unguarded packets. In the transition band it buys the within-bank pairs of a succession of balanced multipartitions. The [triangle-density curve of Razborov](https://people.cs.uchicago.edu/~razborov/files/triangles.pdf) makes the additive constant computable.

Use the same board: disjoint prime packets of masses s_j=c j^(-1/2)+O(j^(-2)), with largest weight O(j^(-2)), and a divergent private-prime bank. By the private-prime argument in the starting note it suffices to buy pure packet pairs. Let b_j be the exact cost of covering every triple of packet j, i.e. the minimum within-bank weight for a bipartition (cf. [finite weighted partition](https://github.com/eliottcassidy2000/math/commit/e32d60672014b4431d29d5dfafeaf78719715e63)). The limit
```
B = lim_(J→∞) [Σ_(j≤J) b_j − (c²/4)log J]
```
exists: the diagonal square-weight errors and the squared balancing errors are summable. Define x_t=3t(t+1)/[3t(t+1)−4t−2] for t≥2. Then the exact asymptotic, for the same Haar exception ε, is
```
C(ε) = (c²/2)log(1/ε) + B + c²[(1/4)log(c^6/4) + J_tr] + o(1),
J_tr = −(1/6)log(9/4) − Σ_(t≥3) log(x_t)/[t(t+1)]
     ≈ −0.2234356565.
```
Here B is the packet-dependent fully protected cost; J_tr is the universal saving from using more than two banks in the transition.

## The penalized packet optimum

For packet j let u_j be the probability of any unprotected original triple and put l_j=−log(1−u_j). Independence across packets makes the exact budget additive: Σ l_j≤−log(1−ε). Penalize l_j by λ. Normalize packet weights to total one and let ρ,t₃ be the ordered edge and triangle densities of the unbought graph. Weighted graphs are covered by Razborov's theorem by rational blowup and continuity. The actual guard cost is s_j²(1−ρ)/2 minus half the squared-weight sum. If U_j is the sum of reciprocal products of unguarded triples, then (1−O(s_j))U_j≤u_j≤U_j: use the disjoint events in which exactly the designated three digits hit for the lower bound. Thus l_j=s_j³ t₃/6+O(s_j⁴).

At x=λs_j the idealized normalized value is
```
F(x)=min_(1/2≤ρ≤1) [(1−ρ)/2 + x g₃(ρ)/6]
    =min_(t=2,3,…,∞) [1/(2t) + x g_t/6],
g_t=(t−1)(t−2)/t², g_∞=1.
```
Below ρ=1/2 the value cannot improve. For each interval between consecutive balanced t-partite edge densities, write the extremizer as t parts of size a and a final part of size 1−ta. Differentiating its triangle density with respect to its edge density gives 3(t−1)a, decreasing along that interval; the curve is concave there. The minimum of the penalized expression is therefore at an endpoint. Comparing consecutive endpoint lines gives x_t, decreasing to 1. An optimal t=T(x) is ∞ for x<1, two for x>9/4, and t for x_t<x<x_(t−1). Ties can be assigned either way. In particular ∫_0^∞ g_{T(x)}dx=6[F(∞)−F(0)]=3/2.

## Passing from the packet optimum to the budget

Use the completely guarding optimum in early packets and weighted balanced T(x)-partitions in the transition; use no guards for T=∞. The approximation errors here are o(1) in the total penalized objective. Details:
- In the region x>3e, the soft Mantel inequality from the starting note and u_j≥e^(−1)U_j give a lower bound b_j−O(w_max,j²) for the exact penalized cost. Each fixed packet attains b_j exactly once λ is large enough (there are finitely many configurations and each unprotected configuration has positive u_j). The summed error tends to zero by domination. Use b_j as the upper construction there.
- Where x≤3e one has j≳λ². The sums of squared-weight errors and λs_j⁴ on these packets are o(1). Therefore the idealized Razborov value gives a lower bound to error o(1). For the upper construction greedily balance the weight of the t banks to within one largest weight and cap t at λ^(1/4), using the unguarded option above the cap. With fixed t the mass-vector ℓ¹ error is at most t·w_max,j, so the weighted edge and triangle errors are O(s_j t w_max,j) and O(s_j² t w_max,j); these errors sum to o(1) in the penalized objective. Above the cap x lies within O(1/t) of 1 and the option t=∞ differs by o(1) in the summed objective. The same estimates, after multiplying by λ, control the constructed exception measure's difference from its idealized value.

For the constructed guardbank put y=j/(c²λ²). Its total exception ledger is asymptotic to
```
(c²/(6λ))∫_0^∞ y^(−3/2) g_{T(1/√y)}dy
= (c²/(3λ))∫_0^∞ g_{T(x)}dx = c²/(2λ).
```
Subtract the fully guarded cost up to j≤c²λ² as a reference. The remaining cost is a Riemann sum on the transition region, with limit
```
c²∫_1^(9/4) [1/T(x)−1/2] dx/x = c² J_tr.
```
Telescoping the thresholds gives the series above. Thus the construction costs (c²/4)log(c²λ²)+B+c²J_tr+o(1), and its penalized cost is the exact infimum to o(1).

For a lower bound at ε, set λ=c²/[2(−log(1−ε))] and subtract λ times the allowed ledger from the penalized infimum. Those terms cancel to o(1). For the upper bound take λ larger by a relative o(1), chosen to make the constructed ledger feasible; this is possible from its proven asymptotic and does not affect the constant. Substituting λ completes the result. All original activation thresholds remain unchanged. This prices row certificates for one legal board and does not resolve unrestricted #25.
