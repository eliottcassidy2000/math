# Different matching banks can clear an odd Smith denominator without changing the bound

Extend [common-graph pair erasure](https://github.com/eliottcassidy2000/math/commit/484818cfbb73d008cb03a81f3c3a36071f12033b) by keeping one site-pair graph G_d *per comparison degree*. Work in the anchor-free all-but-one model. Let M=J−I in m=D+1 channels, set y_i=M x_i, let u be the integral half-demand on the cleared grid, and let x*=M⁻¹u be strictly positive. The edge constraint in degree d is y_(i,d)+y_(j,d)≥2u_d. The one-site dual λ=M⁻ᵀc is assumed strictly positive, as in the [forced-denominator construction](https://github.com/eliottcassidy2000/math/commit/ebab6026fdf16896c94a99eba6443cc23923c79c).

**The old value is preserved iff each G_d has a fractional perfect matching.** For sufficiency, use one such matching per degree and weight by λ_d. All-half attains the bound. For necessity, if a degree has no fractional perfect matching, choose a nonnegative fractional vertex cover b of weight less than k/2 on that degree's graph. Replace only that degree's load vector y_d=u_d·1 by (1−ε)u_d·1+2εu_d b. These loads are feasible, and x_i=M⁻¹ y_i stays positive for small ε. The objective decreases strictly since λ_d>0.

**Exact modular repair test when every kept graph is a perfect matching.** Let H be their union on the site labels, and S=Σu_d. Every kept edge is tight at any optimum. On a matching edge in degree d, the adjustments to its endpoints are opposite integers if we seek integral x. Write δ for these adjustments. Since M⁻¹ y=(Σ y)/D·1−y, integrality is equivalent to the total adjustment at each site being −S modulo D. In each component of H a signed sum of edge variables can realize exactly the vertex vectors whose total is zero mod D. This follows constructively by routing residues along a spanning tree, starting at leaves. Hence integral optima require
```
D | |C|·S  for each connected component C of H.
```
This is also sufficient when min_j x*_j>D+1. Choose the edge variables as balanced residues of magnitude at most D/2. Each site sees at most one edge per degree; its total adjustment is at most mD/2 in absolute value. Thus each coordinate of M⁻¹δ deviates from zero by at most (m+D)/2=D+1/2, and all repaired x remain nonnegative. This margin is only sufficient. The graph congruence itself is necessary without a margin. More generally, for fractionally matchable graphs use their edges belonging to some fractional perfect matching: their connected bipartite components provide signed shore columns and their nonbipartite components give no freedom. That yields the analogous modular necessary test; extra slack inequalities on other retained edges must still be checked.

## Six sites remove a denominator three at unchanged value, with no new remainder

Take the actual comparison primes (17,19,23,29) and half-demand u=(693,616,504,396), obtained from L=11088. Then S=2209 and M⁻¹u=(43,120,232,340)+(1,1,1,1)/3. Use matching {12,34,56} in degrees 17,23,29 and matching {23,45,61} in degree 19. Their union is connected, of size six, so passes the test. An explicit optimum is
```
site 1: 43 120 233 341
site 2: 44 120 232 340
site 3: 44 120 232 340
site 4: 43 120 233 341
site 5: 43 121 232 340
site 6: 43 121 232 340
```
Each retained pair has the two required half-demands in its own degree. Equivalently the six rows sum to 6 M⁻¹u. Using a *single common matching* in all degrees would instead force components of size two, leaving denominator three. More generally, joining two alternating matchings on 2D sites clears the modular obstruction for any D, under the stated positivity margin. The repair comes from changing what is compared, not by adding a residue column. This is a comparison-LP result, not existence of integer starts.
