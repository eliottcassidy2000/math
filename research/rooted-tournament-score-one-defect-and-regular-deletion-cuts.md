# Rooted tournament counts: the exact defect behind the 3→4→5 pattern

Combine the [observer-blind versus coupled count](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-perspectives-curiosity-observer-blind-vs-coupled-and-the-defect-that-is-the-key-to-LRC-s580o.md), the [observer-extension payload](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/observer-extension-payload-codex-s218.md), and the [level-five cusp identification](https://github.com/eliottcassidy2000/math/blob/f5abf34d9ed31437c6f4de640eb16e6fad2294c2/research/level-five-cusps-tournament-mirrors-and-ferrers-hull-coefficients.md). Let A_N be the number of ordinary unlabeled N-vertex tournaments (A_0=1), and P_n the number marked at one vertex up to isomorphism. Thus P_n is the sum of vertex-orbit counts over the A_n classes, not nA_n.

## Score-one transport and the exact deficit

Adjoin a new marked vertex beating exactly the old marked vertex. This is a bijection from the P_(N−1) rooted parents to N-vertex tournaments marked at a vertex of score one (outdegree one). Let a_k count ordinary N-vertex tournaments with exactly k such vertices. Their internal edge budget gives k≤3. At k=3 the vertices form a directed sink triangle: they use all three wins internally, so they constitute one orbit. Hence a₃=A_(N−3).

At k=2, canonically name the vertices u→v. Then u beats only v, and v beats a unique outside vertex w. Delete u,v and mark w. Every outside vertex other than w beats both u,v and cannot have score one; w beats u but loses to v, and has score one exactly if it is a sink in the exterior. So a₂=P_(N−2)−A_(N−3), with the subtracted term counting rooted exteriors whose root is a sink. The degree-one pair has two different root orbits since its internal arc orders it. At k=1 there is one root orbit. We get the exact equations for N≥3:
```
a_3 = A_(N−3)
a_2 = P_(N−2)−A_(N−3)
a_1 = P_(N−1)−2P_(N−2)+A_(N−3)
a_0 = A_N−P_(N−1)+P_(N−2)−A_(N−3)
A_N−P_(N−1) = a_0−a_2.
```
At N=4 the unrepresented and double-represented class counts are 1 and 1; at N=5 they are 3 and 3. Equality is cancellation, not a bijection of child classes. At N=6 the histogram (a₀,a₁,a₂,a₃) is (18,26,10,2), giving 56−48=8. Converse supplies the dual count.

## Regular deletion, with the tetrahedral chart

Delete a marked vertex from a regular tournament of order 2m+1. The survivor scores are m and m−1, in equal counts. The root must beat the high group and lose to the low group, so every such parent has exactly one regular completion and the same stabilizer as the marked child. For m=2, call the high pair a→b and low pair c→d. Degree forces b to beat both lows, a to beat c, and d to beat a. Under converse the canonical tuple becomes (d,c,b,a), an even reversal. On each tuple-parity sheet, the directed tetrahedron edge (a,d) is a bijective address; swapping a,d reverses that edge in place. The high-score edge (a,b) does not have this property. This pins exactly which 12 objects the cusp sheet retains.

Now delete an unordered pair from a regular order-2m+1 tournament and name the missing vertices by their arrow a→b. For a survivor Q define deficit i(v)=m−d_Q⁺(v). Completion is possible exactly when all deficits lie in {0,1,2}. Writing B_i for the three strata gives |B₀|=|B₂| and |B₁|=2k+1, by summing degrees. Attach all B₀,B₂ deterministically (lose to both or beat both); choose any k+1 vertices of B₁ to beat a, with the others beating b. This balances both deleted scores and yields a labeled fiber of size binom(2k+1,k), and a marked unordered-pair fiber up to isomorphism given by Aut(Q)-orbits on these subsets. Under converse the names a,b exchange and all arrows reverse, so the chosen subset stays the same. At order five the transitive triangle has one completion; the cyclic triangle has three labeled completions, one under its rotations. They are the two double-deletion perspectives.

## More general score templates near saturation

For any score t≥1 the same internal-edge budget gives at most 2t+1 equal-score vertices. Equality forces a regular sink block of that size, counted by Reg_(2t+1) A_(N−2t−1). For exactly 2t such vertices, first choose an internal tournament U on 2t vertices with all scores at most t and an exterior tournament T. For each u∈U choose a subset of exterior vertices of size t−d_U⁺(u) that u beats. The total number of specified wins is exactly t. Take orbits of the **whole incidence** under Aut(U)×Aut(T), not products of independently quotiented subset choices. An exterior vertex beats at least t of the block, so it attains score t itself iff it is an exterior sink attacked by every one of the t cut wins. This occurs exactly when U is almost regular and the deficit-one vertices all share that same target. Subtract the rooted regular completion counts times A_(N−2t−1) for this case, using the canonical one-deletion bijection above (N≥2t+1). It is a recursion with explicit cut data.

For score two, the four-vertex block with max score two is either a directed triangle above a sink or the almost-regular tetrahedron. In the first, the sink must choose two distinct targets, giving an unordered pair perspective of the exterior. In the second, the two low vertices are intrinsically ordered and each chooses one target; distinct targets give an ordered pair perspective; coincident targets give a vertex perspective unless the target is an exterior sink. Thus for N≥5, if Q_j,U_j denote ordered and unordered distinct-pair perspective counts on j vertices, the count with exactly four score-two vertices is Q_(N−4)+U_(N−4)+P_(N−4)−A_(N−5); the count with five is A_(N−5). This gives a literal score-slice extension of the tetrahedral cusp dictionary without claiming that it reconstructs all general children or solves Chan–Pak.


## Observer score generating polynomial

For a fixed old tournament and one new marked vertex, the outgoing cut is an arbitrary subset of old vertices. Let C_n(z) count these marked extensions by the outdegree of the new vertex. Summed over unlabeled old tournaments, Burnside gives
```
C_n(z) = Σ_(λ odd ⊢ n) [2^O(λ)/z_λ] ∏_(parts a of λ)(1+z^a),
O(λ) = Σ_i (λ_i−1)/2 + Σ_(i<j) gcd(λ_i,λ_j).
```
The fixed outgoing subset is any union of permutation cycles. Odd cycle types are exactly the nonzero terms in the old-board enumeration, and O counts their unordered pair orbits with no swapped return, so each contributes 2^O(λ) fixed boards. This gives simultaneously C_n(0)=A_n, [z]C_n=P_n, C_n(1)=P_(n+1), and z^n C_n(z^(-1))=C_n(z) by converse. The constant and degree-one coefficients keep the root: replacing C_n(1) by A_(n+1) without the separate vertex-orbit accounting is the precise loss.
