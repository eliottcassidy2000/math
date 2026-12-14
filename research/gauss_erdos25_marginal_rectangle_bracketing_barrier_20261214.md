# Two exact marginals do not bound the activated-board tail by rectangles

The [two-anchor Ferrers theorem](https://github.com/eliottcassidy2000/math/commit/f9a567ac841bcbf0b6902a5b2c890d29a7436ab1) uses a finite union of marginal rectangles to bound an activated union from above. Without the profile-order hypothesis, this method can fail maximally, even on an arithmetic board whose density is easy to prove by the original reciprocal screen.

**Theorem.** For every ε>0 there are two disjoint prime banks and a two-anchor board U=⋃_i A_i×B_i, one rectangle per pair of primes, such that μ(U)<ε but any finite union of measurable rectangles containing U modulo μ-null sets has Haar mass one. Here there is an actual arithmetic board with distinct physical moduli and Σ1/m<ε, so its activated hit density is its small Haar value. The bad measures below are comparison measures, not logarithmic empirical measures of that board.

**Construction and absolutely continuous couplings.** Start far enough out among the primes and group consecutive primes into pairs p_i<q_i. Put A_i={p_i divides the left value}, B_i={q_i divides the right value minus 1}. The arithmetic rule has modulus p_iq_i. Write α_i=1/p_i and β_i=1/q_i. Then Σ_i α_iβ_i<ε, while Σ_i β_i=∞: the total difference Σ_i(α_i−β_i) is bounded by telescoping across the interleaving and the sum of both reciprocal sequences diverges.

For a fixed K, choose a finite K<M(K) with ∏_(K<i≤M)(1−β_i)<1/K. Keep all prime pairs independent outside this block. Inside it, couple their divisibility bits by using the same uniform number on [0,1], thresholded at α_i and β_i, and draw the other p-adic digits conditionally and independently given the bits. Distinct pairs are independent. Call the resulting law γ_K. Both full bank marginals remain exactly Haar. The law γ_K is absolutely continuous with respect to product Haar, since only finitely many coordinates change and the four bit combinations all have positive mass in the original product at each such coordinate. Meanwhile γ_K(U)≥1−1/K.

**Rectangular convergence.** For any cylinder rectangle in finitely many primes, γ_K and Haar give identical probabilities once K is past those primes. For arbitrary measurable factors E,F, approximate each by cylinder sets E',F' in its own marginal. The error in the rectangle under either law is at most μ_P(E△E')+μ_Q(F△F'), because the marginals are exactly fixed. Hence γ_K(E×F)→μ(E×F). Finite unions of rectangles converge as well, by inclusion-exclusion. If such a union V covers U modulo Haar-null sets, absolute continuity at every K gives γ_K(V)≥γ_K(U), so μ(V)=1.

**Arithmetic contrast.** The actual activated tail beyond index I costs at most Σ_(i>I)1/(p_iq_i) in normalized harmonic mass, and the same bound for its upper natural density: in a residue mod m, the count at n≥m is at most floor(X/m) and the jth hit is at least jm. Finite residual profiles are periodic. Thus the true hit density is μ(U), not the excess of the comparison measures.

**Why charge and gluing are complementary.** Approximate agreement on arbitrary finite lists of rectangle reads, even with exact marginals and absolute continuity, does not pay the upper-envelope cost of a diffuse infinite spread of rows. What repairs this example is paying the reciprocal cost before bracketing. To extend the Ferrers proof to the unrestricted problem one needs a decomposition that controls both the orderable profiles and the residual reciprocal/activation budget, rather than a stronger marginal equidistribution theorem alone. No counterexample to [Erdős #25](https://www.erdosproblems.com/25) is claimed.

### Exact finite paired-bit check

For a pair of prime thresholds the common-uniform coupling has masses β, α−β, 0, 1−α in bit order (11,10,01,00). It preserves both marginals and is absolutely continuous under the independent bit law. The check below confirms these identities on 4,950 reduced rational threshold pairs with common denominator.

```python
from fractions import Fraction as F
count=0
for a in range(1,101):
    for b in range(1,a):
        alpha,beta=F(a,101),F(b,101)
        mass=(beta,alpha-beta,F(0),1-alpha)
        baseline=(alpha*beta,alpha*(1-beta),(1-alpha)*beta,
                  (1-alpha)*(1-beta))
        assert sum(mass)==1 and sum(mass[:2])==alpha and mass[0]+mass[2]==beta
        assert all(x>=0 and y>0 for x,y in zip(mass,baseline))
        count+=1
assert count==4950
```
