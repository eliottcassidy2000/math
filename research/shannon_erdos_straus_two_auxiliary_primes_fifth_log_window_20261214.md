# Two auxiliary primes give a fifth-power log-log saving in the Erdős–Straus near-quarter window

**Theorem.** For each fixed A>0, all but O_A(X exp(−c_A(log log X)^5)) primes p in [X,2X] admit an Erdős–Straus decomposition whose smallest denominator x has 0<4x−p≤(log X)^A, for a constant c_A>0. This improves the [fourth-power localized bound](https://github.com/eliottcassidy2000/math/commit/89824fd586a6af2f6b5c0c2b72af45c37b552c46), not the unrestricted exceptional-set bound and not the all-prime conjecture.

The new certificate keeps two coprime small divisors and **two** auxiliary prime factors. Ordinary Bonferroni on individual pairs is not used: multiple edges can share a prime. Instead the square of a truncated matching polynomial has two copies, so compatible overlap components are only paths and cycles. This specializes the method in [Trybushnyi, Sections 2–3](https://arxiv.org/html/2611.14167v1#S2) to an overlap graph of degree at most two.

## Arithmetic and the overlap bound

Write L=log log X, M=(log X)^A, H=(log X)^(A/2), and S=floor((log X)^δ) for 0<δ<min(1/2,A/16). Work in each coprime cell p≡r mod B=4 lcm(1,…,S), r≡1 mod 4. The omitted residue class 3 mod 4 has the elementary residual-one solution. Let P_1 contain primes between exp((log X)^(1/4)) and exp((log X)^(1/2)), and P_2 between exp((log X)^(3/4)) and Z=exp(log X/L^7). Each band has reciprocal-prime mass ≍L. Every prime in either band exceeds M and is coprime to B.

For H≤m≤M keep the coprime pairs s,t≤S with m≡−r mod 4st. In row x=(p+m)/4, define an event for q∈P_1, w∈P_2 if qw≡−t/s mod m, by imposing p≡−m mod both q and w. Then s q w|x and t|x, so E=x s q w/t divides x² and E≡−x mod m. The two factors pE and p x²/E yield the same hyperbola identity as the fourth-power construction and other denominators greater than x. Since H>2S², there is at most one retained reduced fraction for a given m,q,w. For different rows m, an event sharing q or w is incompatible, since those primes exceed M. Two different events on the same pair q,w, if they exist, therefore cannot simultaneously hold.

Let e=(m,q,w), λ_e=1/(qw), and μ=Σ_e λ_e. In the CRT probability model this is the event probability. For fixed m,s,t and q∈P_1, Siegel–Walfisz (uniform for m≤M) gives mass ≍L/φ(m) in P_2 for w in the required residue. Summing q gives ≍L²/φ(m). The coprime harmonic sum and weighted row progressions used in the fourth-power proof imply the retained μ≳_A L⁵: replace 1/φ(m) by 1/m and use the progression harmonic sum log(M/H)/(4st)+O(1/H). Distinct fraction classes justify summing. Trim arbitrary events once mass first exceeds cL⁵ with suitably small fixed c>0, so μ≍_A L⁵ uniformly in the cell; the overshoot is negligible. Trimming cannot increase overlap.

Uniformly at a fixed row m and one fixed auxiliary prime q in either band, the sum of 1/w over possible neighbors in the other band is at most
```
Δ = O_A(L S² H^(−3/4)) = exp(−Ω_A(L)).
```
Indeed there are at most S² classes for the second prime, each of reciprocal mass O(L/φ(m)) by Siegel–Walfisz, and φ(m)≫m^(3/4). The Siegel–Walfisz errors are smaller than any power of log X at these endpoint scales. The bound includes the reverse direction. At a given auxiliary prime q, the sum of incident edge weights is at most MΔ/q.

## A degree-two overlap sieve

In the cell write j=(p−r)/B. Events become one class of j mod qw. Put
```
F_k(j)=Σ (-1)^|I| · 1[all events in I occur at j],
```
summing over sets I of at most k events whose prime supports are pairwise disjoint (matchings). If no event occurs, F_k=1, while F_k²≥0 always. Average the square in the CRT model, in which each auxiliary-prime residue is independent. Define Z(y,z) as the two-copy matching sum, with y tracking the first matching and z tracking the second and with nonnegative coefficients given by CRT probabilities. We allow all sizes in Z. Coefficients of bidegree ≤(k,k) are exactly those in the average square. CRT rounding from the model to integers in the cell contributes at most (1+#events)^(2k), since each joint event is either inconsistent or one residue class. Here #events≤M Z², where this occurrence of Z denotes the upper prime cutoff.

For completeness the required partition estimates are
```
Z(−1,−1) ≤ exp(−μ+o(μ)),       Z(2,2) ≤ exp(8μ+o(μ)).
```
To prove them decompose the union of two matchings into connected components of its prime-support graph. Components in distinct supports have multiplying probabilities; inconsistent components vanish. Within each nontrivial compatible component all edges use a single row, by the shared-prime observation. An isolated edge can appear in the first matching, the second, or both, giving its combined activity (y+z+yz)/(qw). Every other component is an alternating colored simple path or cycle on at least three distinct prime vertices; a doubled edge cannot meet another edge because it consumes both colors at both endpoints. On its v vertices the joint probability is the product of their reciprocals, and the color weights at either evaluation point have absolute value at most 2^v. A path has only two alternating colorings and a cycle at most two. Two components are incompatible if they share a prime.

Here are explicit summability estimates sufficient for the [real Kotecký–Preiss/Dobrushin bound in Section 3](https://arxiv.org/html/2611.14167v1#S3). For any fixed constant D>1, the sum of absolute activities of v-vertex nontrivial components, with extra factor D^v, is at most μ(C_D)^v v² Δ^(v−2). Indeed root the component at an oriented edge, then grow the ordered path on its two ends; each fresh prime costs at most Δ. For a cycle close the path at its prescribed first vertex; the final edge is unique if possible, costs no new probability, and carries at most a constant. Counting rooted expansions, colorings and split positions only overcounts by the displayed exponential and polynomial factors. The same estimate for components containing a fixed prime q holds with μ replaced by MΔ/q, by rooting at an edge adjacent to q. The estimates also cover v=2 for isolated edges with a larger constant. Since Δ→0, they give O(μΔ) total non-isolated activity and a uniform incident activity bound γ=O(MΔ/min(P_1∪P_2))=o(1), even with any fixed exponential support weight.

To apply the real bound choose c(P)=2|w(P)|e^{|supp P|} for each polymer P of either evaluation. Then the sum of c over incompatible polymers is at most O(γ)|supp P|, and max c(P)=o(1). For large X, |w(P)| exp(sum incompatible c)≤c(P)/2≤1−exp(−c(P)). The resulting upper bound on log Z equals the sum of activities plus O(γ μ), since the exponential correction is controlled by the support-weighted sum just proved. The isolated-edge sums are exactly −μ and 8μ at the two evaluation points; all other activities contribute O(μΔ). This proves both estimates. One can use the cited real criterion directly with finite polymers; no convergence of an infinite series is needed for the partition identity.

Finally, by nonnegative coefficients the difference between the signed truncation and Z(−1,−1) is at most 2^(−k) Z(2,2). Take k=ceil(20μ), so the CRT average of F_k² is O(exp(−μ/2)). The rounding error per cell is X^o(1) since k=O(L⁵) and log Z=log X/L^7. There are B=X^o(1) cells. Summing their main terms and errors gives O_A(X exp(−c_A L⁵)), as required. This uses no equidistribution of the original primes p across products of auxiliary primes; it counts all exceptional integers in the selected coprime cells.

**Why the matching square matters.** Direct inclusion–exclusion on pairs allows dense same-row complexes, even though the expected extension weight is small. Taking a matching sum and squaring caps the overlap degree at two. The negative isolated-edge weight is preserved, while every larger component has a genuine small extension factor. That is why the second auxiliary logarithm can be used without treating shared prime factors as independent.
