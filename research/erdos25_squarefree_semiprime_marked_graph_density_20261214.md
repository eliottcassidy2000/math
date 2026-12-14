# Erdős #25 holds for squarefree semiprime moduli with arbitrary residues

**Restricted result, not a solution of [Erdős #25](https://www.erdosproblems.com/25).** Take any board of distinct moduli pq with different primes p,q and arbitrary residues modulo those moduli. At a modulus m keep the prescribed activation n≥m. Then the activated union has ordinary natural density (and hence also logarithmic density), equal to the Haar mass of the unactivated union of cylinders. One may also include arbitrary prime powers. Any further finite activation delay for each individual rule, never earlier than its physical modulus, preserves the conclusion. No coherence, summability of reciprocal moduli, comparison of row profiles, or common anchor is required.

The [local phase-screen method](https://github.com/eliottcassidy2000/math/commit/83dddd4a221e2f5ae771e1bb30e963dd715cec99) gives the protected cost of discarding one congruence. The [two-anchor Ferrers result](https://github.com/eliottcassidy2000/math/commit/f9a567ac841bcbf0b6902a5b2c890d29a7436ab1) handles a separate class allowing composite factors. Here primality reduces the whole board to an edge graph, and we derive the needed screens from a Haar mass deficit itself.

## Marks, edges, and a protected uniform cost

A vertex v=(p,a) means the class a modulo p, with weight w_v=1/p. An edge joins the two marks of a rule modulo pq. Under Haar, for each prime exactly one mark is chosen uniformly, independently of the choices at the other primes. Multiple different marks at a single prime are mutually exclusive, not independent. For a mark v define its weighted degree d_v=Σ_(u∼v) w_u (possibly infinite).

Use either the uniform count on [1,X] or normalized harmonic measure H_X^(-1) Σ_(n≤X) 1/n. A single residue modulo m, activated only at n≥m, has ordinary proportion **and** harmonic mass at most 1/m at every X: its j-th permitted positive hit is at least jm. In particular there are at most floor(X/m) permitted hits. This bound is also its unactivated Haar mass. An incident edge of a mark modulo p is activated at n≥pq≥p, so all such activated hits are covered by the corresponding activated mark at a uniform cost of w_v. Finally, if the Haar mass of an unactivated union is 1, increasing finite subunions already force natural and logarithmic density 1: each finite board differs from its periodic version by only a finite initial part.

## 1. If Haar misses anything, the heavy marks admit a summable screen

Let U be the unactivated union and assume μ(U)<1. For sufficiently large finite D the set H_D={v:d_v>D} has finite total weight. To see this, suppose instead the weight diverges for every D. Fix C>0, take D=2C+1, and select a finite ordered sublist of H_D of total weight W between C and C+1. The probability at least one selected mark occurs is ≥1−exp(−W), since within each prime the selected classes are disjoint, while the prime coordinates are independent.

Condition on which selected mark v occurs first in the chosen order, among events of positive probability. For primes other than v's prime, the condition rules out exactly the earlier selected residue classes. It does not otherwise link those prime coordinates. Removing those forbidden classes from the neighbors of v loses at most W of their original total width; the conditional probabilities of the remaining classes can only increase. Across distinct neighbor primes the events remain independent, and within each prime one sums the conditional probabilities of its allowed neighbor classes. Thus the chance of missing every neighbor, under this condition, is ≤exp(−(D−W))≤exp(−C). The same statement for an infinite degree follows by using increasing finite neighbor lists. Therefore μ(U)≥(1−exp(−C))². Sending C to infinity contradicts μ(U)<1.

In particular, for any ε>0 one can keep finitely many heavy marks and charge the entire remaining heavy tail at uniform activated harmonic cost ≤ε, by the protected single-mark bound. The unactivated Haar error is also at most ε. Quantitatively if μ(U)≤1−η, take C with (1−exp(−C))²>1−η; the aggregate weight of all marks of degree >2C+1 must be <C (otherwise use a finite sublist reaching C, or arbitrarily close and then use the strict margin).

## 2. Each of the finitely many retained stars is harmless

For a fixed mark v=(p,a), its star means all its incident rules, not just edges from v to light marks. If d_v<∞, the incident moduli have reciprocal sum w_v d_v<∞; finite subunions approximate the activated union uniformly in harmonic measure and also in Haar measure. If d_v=∞, conditional on v the independent neighbor prime events have a divergent sum of widths, and the unactivated star fills the mark cylinder up to a Haar-null set. A finite activated star prefix can thus approach the Haar mass w_v. The *extra* activated hits from the omitted edges are contained in the periodic mark cylinder minus that finite activated star prefix, whose natural density is as small as desired. So here too the whole star can be approximated from inside in upper natural density. This proves the needed assertion for any finite union of stars, with no independence between the stars.

## 3. The light graph has summable edge costs when Haar mass is less than one

Remove edges incident with heavy marks. In a finite subgraph F of what remains, put Z=the number of satisfied edges in a Haar sample and M=E Z=Σ_((u,v)∈F) w_u w_v. Two edges with disjoint prime sets are independent. Overlapping edges with incompatible marks contribute zero, and an overlap with one common compatible mark v contributes w_v times the product of the other two weights. Two distinct edges on the same pair of primes cannot both be satisfied if their marks differ. Hence
```
E Z² ≤ M + M² + Σ_v w_v (Σ_(u∼_F v) w_u)²
     ≤ M²+(1+2D)M.
```
The last inequality uses d_v≤D and Σ_v w_v d_v(F)=2M. Cauchy–Schwarz gives Pr(Z>0)≥M/(M+1+2D) for M>0. If the light reciprocal modulus sum diverged, finite F would have unbounded M and the full board would have Haar mass 1. Therefore the light graph has summable edge costs under the standing assumption μ(U)<1. (If μ(U)≤1−η, that sum is at most (1+2D)(1−η)/η.) It can be approximated from inside by a finite activated subunion, uniformly in harmonic measure and in Haar.

## Finish and scope

If Haar mass is 1, the finite-union argument already finishes. Otherwise first remove a heavy tail of arbitrarily small cost, approximate the retained finitely many stars from inside, and truncate the light edge sum. Together these show that the excess over a suitably chosen finite activated subunion is arbitrarily small in upper natural density and Haar measure. Any finite activated board has natural density equal to its corresponding periodic Haar mass. Hence the full natural density is exactly μ(U) under the original modulus activation, without modifying any of the rules.

Additional prime moduli form a rank-one board: their full union either has summable reciprocal costs or Haar mass 1. Additional prime powers p^e with e≥2 have summable reciprocal costs altogether, since Σ_p Σ_(e≥2) p^(-e)<∞. Finite approximation therefore accommodates those additions. As a simple nonsummable example with noncoherent residues, take each modulus 2q for q odd prime, fix the even condition and give q the residue floor(sqrt(q)). No fixed integer anchor (nor finite list of them) covers those q-parts at large q, but this infinite star has exact log density 1/2. More complex light-plus-hub graphs need not have any Ferrers shape either.

The same proof permits one predetermined power q_p=p^e(p) per prime in the two-factor family, with rules of modulus q_p q_q. Read its vertices modulo q_p with weight 1/q_p; independence across primes, first-active conditioning, and protection from activation are unchanged. This does not require the exponents e(p) to be uniformly bounded, but does require a single resolution per prime inside that board.

The proof is a graph result. It does not control arbitrary moduli pqr: conditioning away earlier marks is a product restriction only for one-coordinate marks, and overlapping higher-order rules need additional control. This is a natural-density theorem for this restricted graph family only.
