# MC3 positive gluing, tournament switches and the frieze of a simplex

For every odd n≥3 there are integral MC3 pair-return reports for the edges of an (n−1)-simplex with a **nonnegative integral lift on every proper face but no global nonnegative real lift**. Every elementary source can be drawn as a switch of one transitive tournament; all its switches have the same unsigned positive frieze. The first new obstruction beyond triangular faces occurs on five vertices: all five tetrahedral faces pass.

This joins the [eighth-wedge/frieze/MC3 chart](mc3_eighth_wedge_frieze_completion_factoring_and_ph.md), the [tournament chirotope and frieze atlas](../01-canon/theorems/THM-4602-tournaments-as-chirotopes-pfaffian-criterion-and-legendre-frieze-strips.md) and [signed MC3 gluing](mc3-all-anchors-signed-gluing-by-lcm-projectors.md). MC3 here is the cycle-return problem for functional digraphs. The [fixed Mondrian seam theorem](mondrian-fixed-seam-uniqueness-and-complexity.md) is the motivation to distinguish local constraints from global geometric realization.

## Period supports are simplex faces; the reports are marginal distributions

Choose distinct primes p₁,…,pₙ and put M=∏pᵢ. Index a source period by S⊆[n], writing s(S)=∏_(i∈S)pᵢ. A copy of the cycle C_s has vertex mass s. The return at a_ij=M/(pᵢpⱼ) sends C_s to gcd(s,a_ij) copies of C_(s/gcd(s,a_ij)), preserving mass and forgetting all membership bits except i,j. Thus the four bucket masses in the ij-report are exactly the marginal on those two bits. One unit in the probability model can be made M units of vertex mass, so all such integral tables correspond to actual integral cycle multiplicities as long as the joint table is integral. More generally, normalized rational feasibility becomes integral after a common scale; no unscaled integer feasibility is inferred from real feasibility. Conversely, any positive source for these reports can use only squarefree divisors of M: every outside prime, and every excess pᵢ exponent, would appear in a forbidden bucket of a report retaining that prime. No positive cycle coefficients can cancel it.

## The same elementary sources are tournament switches

Order the n vertices. For a subset S, switch the base transitive tournament by reversing exactly the edges crossing S and its complement. Start with v₁=(1,0), v_i=(n−i,1) for i≥2, and multiply v_i by −1 for i∈S. All determinants are nonzero. Their signs give precisely the switched tournament; their absolute values are independent of S. Before switching, consecutive minors and the (1,n) minor are 1, and the minors are positive integers. They give the same positive frieze after taking absolute values for every S. It is the **edge sign**, not an unsigned Plücker magnitude, that records i,j's disagreement. S and its complement give the same switched tournament; with fair one-bit marginals, the disagreement d_ij determines the whole pair table:
[
 Pr(00)=Pr(11)=(1-d_{ij})/2,qquad
 Pr(01)=Pr(10)=d_{ij}/2 .
]
Any cut distribution can be symmetrized under complementation to obtain these fair marginals without changing d. Consequently nonnegative rational feasibility of fair pair reports, up to common scaling, is **exactly membership in the convex hull of cut vectors** of the simplex edges. Three vertices give the simplex with corners 000, 110, 101, 011 in disagreement coordinates. Local frieze consistency survives in every elementary switch; it does not certify that a shared positive mixture exists.

## A sharp failure on all odd simplex sizes

Set n=2k+1. On every 2k-vertex face use all its k-subsets equiprobably. For every retained pair this supplies fair marginals and disagreement
[
 d_*=rac{k}{2k-1}.
]
The full face lifts can use mass M on each k-subset, so all reports have the same total mass L=M binom(2k,k), and the smaller faces inherit lifts. A putative full lift would give a distribution on cuts of K_(2k+1); any such cut crosses at most k(k+1) edges. The desired reports sum to binom(2k+1,2) d_* = k(k+1)+k/(2k−1), which is larger. This proves nonexistence even with nonnegative real coefficients. The reports agree at all common least returns: the remaining coordinates on any overlap are zero, one or two fair bits with the same table. The signed projectors therefore still give a signed integral lift.

For n=5 one may use primes 2,3,5,7,11 and total mass 13,860. Each pair requires masses 2310(1,2,2,1) in the four binary buckets. Every tetrahedral face has six equiprobable two-versus-two cuts, but a five-vertex switch crosses at most six edges and the ten reports demand 20/3. So even checking all tetrahedra is not enough. Direct cycle-return replay gives face-table integer counts (1,2,2,1), (4,6,6,4), (15,20,20,15) at n=5,7,9, respectively.

This also gives an exact uniform repair cost. If each edge's disagreement can move by at most ε, the total cut bound implies ε≥1/((2k−1)(2k+1)). Mixing maximum cuts uniformly (and their complements) realizes disagreement (k+1)/(2k+1) on every edge, attaining equality in real normalized mass. A common integer rescaling represents both tables. This is a loss of positive gluing, not a missing determinant identity; it gives an explicit target for any Mondrian wire that purports to enforce global agreement of local seam reports. It is not a geometric wire, an unrestricted Mondrian reduction, or a result on P versus NP.
