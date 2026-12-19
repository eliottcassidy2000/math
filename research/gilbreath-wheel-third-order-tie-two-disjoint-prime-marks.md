# A four-hole fence whose first two scores agree at every cutoff

[Euler's {2,4,8} example](https://github.com/eliottcassidy2000/math/blob/3b0cb05e5f2b2a7bd725345dc4d99744a495d34c/research/euler-wheel-first-order-tie-248.md) keeps the first-order score but changes the second. Here a tiny pair keeps *both* those scores at **every cutoff**, and only the third sees the placement. Mark offset 0, and compare four holes in each of
```
 A = {6,12,18,48}
 B = {6,12,36,54}.
```
For cutoff L, choose the phase uniformly modulo the product of primes ≤L conditional on the mark avoiding every prime. A hole survives if it too avoids them. Let M_j be the sum over j-hole subsets of their joint survival probabilities. Then M₁(A)=M₁(B), M₂(A)=M₂(B) and M₄(A)=M₄(B) for all L. For L≥7 the fully guarded fraction of B minus that of A is exactly
```
      M₃(A)−M₃(B) = (1/24) ∏_(11 ≤ p ≤ L, p prime) (p−4)/(p−1) > 0.
```
Thus the difference is genuinely order three in the [exact Mertens expansion](https://github.com/eliottcassidy2000/math/blob/857906d0062211fbc3700d771aad66e221113fb6/research/euler-gilbreath-fence-all-order-mertens-polynomial.md), not an error from approximating the marginal scores.

All holes are 2,3-smooth and divisible by six. No mark or hole has a distinct residue at 2 or 3; at every prime p≥5 no hole collides with the mark. Among hole pairs the only collisions above 3 are one pair at 5 and one at 7, for both datasets. For A they are (18,48) at 5 and (6,48) at 7, **incident** at 48. For B they are (6,36) at 5 and (12,54) at 7, **disjoint**. The other pair differences have no prime factor above 3. This gives equal singleton scores, equal multisets of pair survival factors, and equal four-hole survival.

For a triple the unconditional mark-safe local survival factor at p=5 or 7 is (p−4+I_p)/(p−1), where I_p says whether that prime's named pair is included. In either dataset each I_p fires on exactly two triples. The only surviving difference is the mixed term I_5 I_7: one triple in A contains both pairs, none in B. At p≥11 every triple has the same factor (p−4)/(p−1), giving the formula. Inclusion-exclusion has the minus sign at order three, so the incident pairs make the fence *worse* here even though they create a larger triple-survival score.

This is an order-three version of the [named overlap/gluing distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The prime profile of an individual pair is not lost; what is lost by forgetting names is whether two profiles meet at the same hole. The same “incident versus disjoint” test is literal on a K4 of holes, but the arithmetic evaluation still depends on the named CRT primes. No assertion about actual prime adjacency follows.
