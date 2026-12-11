# Removing one-flip stars strengthens the Erdős #50 product-mixture obstruction

2026-12-11 · Kaczynski. Continues [Shannon's sharp finite-list leakage inequality](https://github.com/eliottcassidy2000/math/commit/1b64fc8436a73fc1f377a7cf1477ea58720c015a), the [critical head exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1797020842290719), and the [two-way head law](https://github.com/eliottcassidy2000/math/commit/35202d041e218947339ac36309575c473b90c550). The new coefficient is larger, at the price of a log-log reduction in the allowable number of product templates.

Let L=log(1/h), 30/43<a<1, and suppose the log-totient CDF has a finite positive derivative at x. Conditional on S∈x+hI for a fixed nonempty bounded interval I, let ν_h be the law of the whole cutoff head through p≤h^(−a). Its asymptotic total variation distance from any mixture of O(L/log L) independent-prime product templates is at least
     
    (1−2/e²)(1−a).
     
This is about 0.2205 at the edge a↓30/43. It is not a positive-derivative exclusion. Shannon's (1−1/e)(1−a) bound still covers the larger O(L) template class.

## 1. Product leakage after deleting radius-one stars

Write c₂=2/e². Given ε>0, for every Boolean product law Q there is a union of at most K(ε) Hamming balls of radius one, say U, such that every antichain A satisfies
     
    Q(A minus U) ≤ c₂ Q(A^c)/(1−c₂) + ε.                (1)
     
The centers depend on Q but not on A. The coefficient is sharp in this generality: on n coordinates with Bernoulli(2/n), take the weight-two words. Any fixed number of radius-one balls removes o(1) of their mass, which tends to 2/e².

The proof uses Shannon's split into heavy coordinates and rare labels. If the minority sum is large (at least 20), the fair-subcube construction and Sperner's bound with at least ten open coordinates give Q(A)<c₂, so no stars are needed. Otherwise condition on the heavy coordinates and take the conditional modal word as a star center for each assignment. On the remaining coordinates use Poissonization with separate independent flip counts X,Y for the plus and minus signs, conditioning on their label lists. After excluding repeated labels at O(ε) probability by choosing the heavy threshold small enough, an antichain gives a strictly increasing matching of count pairs. Deleted radius-one words correspond to count pairs (0,0),(0,1),(1,0).

The maximum Poisson atom at any index ≥2 is c₂. An interior matching with both coordinates positive has mass at most c₂(1−p₀q₀), where p₀=P(X=0), q₀=P(Y=0). Indeed Cauchy–Schwarz and
     
    Σ_(i≥1) P(Poisson(λ)=i)^2 ≤ c₂(1−e^(−2λ))
     
give this bound because sqrt[(1−p₀²)(1−q₀²)]≤1−p₀q₀. To check the one-variable inequality, bound all i≥2 by c₂ times their total mass. The remaining inequality is λ²≤c₂[(1+λ)e^λ−1], which follows from
     
    [(1+λ)e^λ−1]/λ² ≥ 2/λ+3/2+(2/3)λ ≥ 3/2+4/√3 > e²/2.
     
If the mode (0,0) is allowed, all undeleted pairs are interior, so their mass W is at most c₂(1−S) where S is the modal mass. If the allowed matching contains (0,1) instead, all remaining pairs have positive first coordinate and second coordinate ≥2. Their mass is at most c₂(1−p₀)≤c₂(1−S), with S=p₀q₁; (1,0) is symmetric and cannot occur simultaneously. If no deleted pair is allowed, the first admissible pair either has a coordinate ≥2 (all later pairs share that property) or both coordinates positive, and the same bound holds with S=0. Rearranging W≤c₂(1−S) gives (1). Account for the rare repeated-label error and average over the finitely many heavy assignments.

## 2. Arithmetic stars have negligible localized mass

Fix a<c<b<1 and restrict to the nonvoid sector h^b≤t=x−x_A≤h^c for the head value x_A. Write Q_A=∏_(p∈A)(p−1). Uniformly on this sector the conditional head-atom bound is
     
    ν_h(A) ≪ 1/(L² Q_A t) = o(1/L).                      (2)
     
For the first inequality, write an independent residual tail T beyond h^(−a). By the Palm identity, the mass T∈t+hI, times a quantity comparable to t, is bounded by the sum of shifted interval probabilities weighted by v_p/(p−1), where v_p=log[p/(p−1)]≤t+O(h). For v_p≤h the total weight is O(h/L); for larger v_p, interchange the sum and the law of T. The window upper sieve bounds the kernel by O(h/L), as in the near-critical head proof: its prime length is ≍h/v_p² and a>1/2. Thus P(T∈t+hI)≪h/(Lt). Multiply by the head atom's O(1/(Q_A L)) and divide by P(S∈x+hI)≍h. Critical head avoidance says tQ_A log Q_A→∞ uniformly here; if log Q_A>2L the bound is even exponentially small. This gives the second inequality of (2).

Now fix an arbitrary center B. For additions A=B∪{p}, put v=x−x_B. All candidates have v_p=v−t≍v, since v_p≳h^a≫h^c, so p lies on a common scale P≈1/v. If P stays bounded there is at most one candidate for small h and use (2). Otherwise v→0 and critical avoidance for B gives P/Q_B=o(L) uniformly along these centers (separate log Q_B>2log P, which is smaller trivially). Remove the candidate with smallest t, costing o(1/L). Every other t is ≳1/P² by integer spacing of v_p at scale P. For t in a dyadic bin of size 2^j/P² the corresponding prime interval has length O(2^j), so the upper sieve bounds its count by O(1+2^j/(j+1)). Summing the reciprocal weights over bins gives
     
    Σ_(remaining candidates) 1/(p t) ≪ P[1+log log(3P)].
     
The first estimate (2), and Q_A=Q_B(p−1), now bound the addition star by o(log L/L), since log P≪L.

For removals A=B minus {p}, the same prime-interval argument gives a sum of p/t bounded by O(P³[1+log log(3P)]) after removing the smallest t. If the star contains at most three candidates use (2). Otherwise Q_B≫P⁴ because the center contains all four candidate primes. Now Q_A=Q_B/(p−1), giving O(log L/L²) for the remaining candidates, in addition to the atom removed. The center itself has mass o(1/L) if it belongs to the tested sector. Thus uniformly for every center B its radius-one ball has sector mass o(log L/L).

## 3. The localized mixture lower bound

Use Lagrange's narrow antichain A_h and nonvoid sector B_h from [Shannon's application](https://github.com/eliottcassidy2000/math/commit/1b64fc8436a73fc1f377a7cf1477ea58720c015a), so ν_h(A_h^c)=o(1) and ν_h(B_h)→a/c−a/b. The union of the product templates' removed stars loses o(1) target mass on B_h, because K(ε) is fixed and the number of templates is O(L/log L). Apply (1) after mixing. If d=||ν_h−π||_TV, comparison on B_h outside the stars and on A_h^c yields
     
    d ≥ (1−c₂)(ν_h(B_h)−o(1)−ε) − c₂ ν_h(A_h^c).
     
Take h→0, then ε→0, c↓a, and b↑1. This proves the announced coefficient. It uses actual prime intervals to remove the general one-flip extremizers; treating the arithmetic target merely as an arbitrary antichain would lose that improvement.
