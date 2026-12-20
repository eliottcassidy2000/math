# A moved Gilbreath source reads chains of negative gates

This lifts [Littlewood's two-cone rule modulo 8](https://github.com/eliottcassidy2000/math/blob/01627e4491eb3ee55a65aafd758969fe8f823992/research/littlewood-gilbreath-one-site-two-cone-mod-eight.md) to every binary precision, with a consecutive-prime test where the two-gate term is necessary. It concerns edits within one fixed comparison chamber; unlike the [whole-board fold ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/b638116764979e64add20f383ce564b33104e749/abstract-concepts/gilbreath-dyadic-all-precision-carry-ledger.md), its input is the signed response from a named site rather than a change of the negative parts across two boards.

Index n+1 odd-number sites by 0,…,n and choose the half-prime coordinates p_j/2. Height 1 produces the half-gaps with positive signs, and height n gives the single apex. Let a negative fold be a pair (h,i), with h the height of its output. Define C_l(j) by summing the following path count over increasing chains of l negative folds:
```
binom(h_1,j−i_1) × ∏_(b=1)^(l−1) binom(h_(b+1)−h_b,i_b−i_(b+1))
                × binom(n−h_l,i_l).
```
Out-of-range lower indices give zero. Put C_0(j)=binom(n,j). If an edit p_j↦p_j+4t preserves the comparison signs, its apex displacement is exactly
```
2t (−1)^(n−j) ∑_(l≥0) (−2)^l C_l(j).
```
Thus modulo 2^s only chains of length 0 through s−2 matter (fewer if t is even). In particular modulo 16 one needs the base modulo 8, single-chain count modulo 4, and two-chain count modulo 2. The odd two-chain condition is a three-segment Lucas test, not just two separate tests against the apex.

**Proof.** A path from the source to the apex has the same unsigned-rule sign (−1)^(n−j). At a negative fold it receives a factor 1−2, while at any other fold it keeps its sign. Expand the product over the negative sites of the path and collect the chosen sites. One path may contribute to many chains; this is the ordinary binomial expansion rather than a count of paths touching exactly l sites. All path segments are unrestricted Pascal steps, giving the product above. The actual signed apex functional is linear when the signs are fixed, including when a tie is marked positive. A fractional common translation of the half-prime inputs has no apex effect. For multiple edits inside the chamber, sum these source responses.

The precision cutoff is sharp as a formal sign polynomial. For any 2≤l≤n−1, source j=1 and the chain of gates (2,1),(3,0),…,(l+1,0) give an odd chain count, equal to one. The degree-l monomial has coefficient of valuation l+1 when t is odd, so terms of smaller degree cannot represent the response modulo 2^(l+2) on all formal sign boards. This does not assert that every formal board is realized on primes.

## Verified consecutive-prime controls

Trial division of all sites between each pair of endpoints confirms the complete lists. Each row has two lists with identical signed comparison words (ties marked positive), equal span, and the indicated single relative move +4 when going from first to second.

| Depth from half-gaps | Edited prime index | First list | Second list | C0, C1, C2 | Apices |
|---:|---:|---|---|---|---|
| 3 | 1 | 27539,27541,27551,27581,27583 | 33107,33113,33119,33149,33151 | 4,4,0 | 2 → 10 |
| 3 | 2 | 15319,15329,15331,15349,15359 | 15091,15101,15107,15121,15131 | 6,5,1 | 0 → 0 |
| 7 | 7 | 52721,52727,52733,52747,52757,52769,52783,52807,52813 | 1396211,1396217,1396223,1396237,1396247,1396259,1396273,1396301,1396303 | 8,14,9 | 0 → 0 |

In the first example the edit is invisible modulo 8 but not modulo 16. In the last two the *incorrect* truncation to chains of length at most one predicts an 8-change modulo 16. The second-chain term exactly cancels it. The only odd two-chain in the depth-seven example is (5,3) then (7,1): the three segment binomial factors are 1,1,1. Direct signed propagation also checked 5,400 formal source/board pairs modulo 64 against the chain-sum recurrence, independently of the prime check.

Three structural links: the [single-layer signed moment budget](https://github.com/eliottcassidy2000/abstract-structures/blob/552d2be57e088b9b53952c26cf90fd2430880601/abstract-concepts/gilbreath-single-layer-flips-moment-budget.md) makes strictly increasing chains reduce to singletons; the [Newton marks atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) warns that integer precision can retain information absent in every binary projection; the [two-sided reciprocal split](https://github.com/eliottcassidy2000/abstract-structures/blob/4689e3b3931b5b2161cb7a5d52b7d029470b7ee7/abstract-concepts/staircase-reciprocal-two-sided-limit-moments.md) supplies a distinct example where a leading cancellation does not determine the next correction. These are interior windows, not the left wall of Gilbreath's conjecture.
