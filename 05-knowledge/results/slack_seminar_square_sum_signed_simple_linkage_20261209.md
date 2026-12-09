# Signed square-sum clocks lift to simple paths

This strengthens [Euler's signed residue-clock walk criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796859469783139?thread_ts=1796855245.499679) to projected-simple paths and simultaneous linkage. Fix even M and a coefficient modulus d divisible by 2M. For distinct x,y, prescribe length parity κ in {0,1} and an alternating root histogram z modulo d. A simple path of length O_{M,d}(1) exists, after any sufficiently small c_{M,d}√N initial vertex deletion disjoint from the terminals, exactly when

- Σ z_r ≡ κ mod d;
- Σ r² z_r ≡ x−(−1)^κ y mod 2M.

Moreover k prescribed disjoint pairs can be served simultaneously as long as k≤c'_{M,d}√N and the initial deletion budget is taken sufficiently small. No repair edges are used. The two tests are necessary by telescoping successive square reflections; r² is well-defined modulo 2M because M is even.

## Neutral macroscopic moves

Work inside the core [1,N/2]. Let A>0 be a multiple of M and h>0, with A,h≤η√N for a small fixed η, say η=1/40. From a core x with x−2Ah still in the core, use the roots s,s+A,s+A+h,s+h for η-independent s in [0.75√N,0.8√N]. The endpoints and intermediate heights are

`x → s²−x → x+2sA+A² → (s+h)²−x+2Ah → x−2Ah`.

All intermediate heights lie in [1,N]. The alternating histogram is identically zero over the integers (as a histogram of root classes mod M), and parity is even. Each of the three intermediate heights is strictly increasing in s. A forbidden vertex rules out at most three s. Collisions among the five vertices exclude only O(1) additional s: the first and third intermediates are always distinct, and every other potential collision involving an intermediate is a nonconstant linear or quadratic equation. Thus each specified neutral move has a simple realization avoiding c√N excluded vertices. Reversing the move also has zero mark.

Any two core sites in the same residue class mod 2M can be joined by a bounded sequence of these moves. For descending x to y, put k=(x−y)/(2M), take a=floor(η√N/M) and H=floor(η√N). Use batches k→k−aH while possible and one batch k→k−ah for the quotient h of the remainder by a. The final remainder r<a uses A=M, h=r. Except for zero omitted batches, the skeleton is strictly monotone and stays in the core. There are O(η⁻²) batches because aH is a fixed positive multiple of N/M for large N. Protect the other skeleton sites and previous internal vertices at each step. Concatenation is a constant-length **simple** neutral path avoiding the specified vertices.

## Lifting the marked word without collisions

If an endpoint lies outside the core, first choose a genuine edge to a fresh core vertex: the interval of sums placing that next vertex in [N/8,N/4] has Θ(√N) roots. At the right endpoint the edge is appended in reverse. Keep these outside/core vertices protected as appropriate, and remove their two known contributions from the target mark, using the concatenation law (κ,z)(κ',z')=(κ+κ' mod 2,z+(−1)^κ z'). The remaining mark still satisfies both tests for the two core terminals.

Pick integer representatives of z, adjusting one coordinate by a multiple of d to make the sum literally κ. Alternate their positive and negative multiset entries. This gives a root residue word of length O(Md) with the assigned parity and signed count; the clock ends at the target residue mod 2M by telescoping the residue reflections. Lift this word one edge at a time from the starting core terminal: choosing the next site in [N/8,N/4] supplies Ω_M(√N) roots of any named class. Avoid the target terminal (unless the empty word already needs no motion), all previously used vertices, and all other forbidden sites. Once the word is realized, its last site has the target class, so append a simple neutral path to the target avoiding the whole prefix except its own starting site. Finally attach the outside edges, if any. The path projects injectively throughout. The constant length lets greedy routing avoid every other terminal and every preceding route using only the same square-root budget for sufficiently small k.


## Prescribing exact length and the signed mark together

For the same fixed M,d, there is L₀(M,d) such that one can prescribe exact lengths ℓ_i≥L₀ and compatible signed marks for all disjoint pairs at once, whenever initial deletions plus Σℓ_i≤c_{M,d}√N. Compatibility adds only κ_i≡ℓ_i mod 2. This uses [the exact-length routing theorem](slack_seminar_square_sum_exact_length_sqrt_budget_20261209.md) in the induced copy on multiples of M²: every square-sum edge in this copy has root class zero mod M.

For each pair choose distinct fresh anchors a,b in the scaled copy; reserve all other terminals and chosen anchors. Both anchors are 0 mod 2M. Write the total target as (κ,z). Take the left connector from x to a with parity zero and signed mark z_L = x(e₁−e₀) mod d. This satisfies its endpoint tests. Prescribe the right connector from b to y with parity zero and mark z_R=(−1)^κ(z−z_L−κe₀). It has total coefficient zero. Its weighted moment is (−1)^κ(−(−1)^κ y)=−y mod 2M by the total compatibility test. Both connectors therefore exist as disjoint simple paths of bounded length, via the signed theorem above. Use the scaled copy to route a to b at exactly ℓ minus the two connector lengths, excluding every already used vertex except those anchors. The remaining length has parity κ, so its signed mark is exactly κe₀. The concatenation has the assigned length and mark. All exclusions remain within the required square-root budget even in the scaled copy, by choosing the ambient constant smaller by a factor depending on M,d. For a single pair this supplies every sufficiently large compatible length up to that budget.
