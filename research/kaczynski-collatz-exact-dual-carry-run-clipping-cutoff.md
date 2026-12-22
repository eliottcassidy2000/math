# Exact finite run-length cutoff for odd-table joins: clip every odd run and keep the full displacement set

Extends [the dual zero-position ternary carry transducer](https://github.com/eliottcassidy2000/math/commit/97b83f7be6ddb86a700b677bfccc423b2fc99fed). For a fixed number e of shortcut even steps, arbitrary odd run lengths can be clipped at a uniform O(e²) cutoff while preserving **all** integer same-count join displacements, including their signs, not just the existence of a join. One may also preserve the strictly coefficient-nondropping predicate. This is an exact pumping law of the marked pair receipt, not an assumption that a long run resembles a shorter physical trajectory.

Put W=2^e-1 and
    B_e = max( e+(e+1) floor(log_3(2W))+1, 1+ceil(e/log_2(3/2)) )
for e>=1. Replace every consecutive run of odd shortcut letters of length >B_e+1 by a run of length B_e+1, leaving every individual zero step and its order intact. Let the original and clipped words have o and o' odds, respectively; their equal-count alternative words are taken with their own corresponding odd counts o or o'. For either sign, the **set of signed integer initial-start displacements for genuine endpoint joins is exactly the same** for the two source words (at sufficiently large legal starts). The source and target elapsed times change together; it does not assert the joined numerical endpoint is identical after clipping.

## Proof by carry-state pumping

Use the dual sum F=Σ 2^j (2/3)^(a_j), with zero labels j and numbers a_j of preceding odds. Comparing two words with e zeros and the same o, the normalized carry difference F'-F is integer exactly when the signed ternary transducer accepts; at zero exponent its residual is d. The state keeps remaining zero counts r,s and signed carry c with |c|<=2W, since |c'|=(2/3)|c+D| and |D|<=W.

Read positive exponents in descending order. A zero-free run of input exponent slots has input allocation u=0. The output can allocate a positive number v of zeros at most e times in the entire run. Between such events, with u=v=0, the update is c→2c/3. If c is nonzero, at most floor(log_3(2W)) consecutive such transitions are admissible before another is impossible: every transition decreases its 3-adic valuation by one, and c's magnitude is bounded. If c=0 and u=v=0, the transition is an exact idle self-loop on the state; it changes neither carry nor remaining zero counts (also no phase record of a zero changes).

Hence any admissible path segment through more than
    e+(e+1) floor(log_3(2W))
consecutive input-empty positive slots contains an idle transition. Delete any excess occurrences of this same self-loop, leaving its entry and exit states intact, to shorten that segment down to the cutoff. Conversely any admissible segment at the cutoff contains a self-loop that can be repeated arbitrarily often. The local state and final d are unchanged, so the whole receipt is preserved in both directions.

An odd run between zero blocks of length r has r−1 empty positive exponent slots and one endpoint slot carrying the next zeros. The same holds for the leading run; a final odd run has r empty slots, up to the endpoint at exponent zero. To account uniformly for the one nonempty endpoint, use an odd-run cap B_e+1 (or equivalently clip the empty-slot lengths at B_e). This is the stated cutoff in the empty-slot convention; in the literal word run-length convention the safe cutoff is B_e+1. The proof preserves all zeros at their respective endpoints, including exponent zero.

## Preserve the strict first-crossing regime

The ballot predicate checks 2^(i+r)<3^i at each completed zero block, with i elapsed odds and r<=e elapsed zeros. Once i>e/log_2(3/2), every such inequality holds irrespective of future zero placements. Our literal odd-run cap is larger than that threshold. Before the first clipped run nothing changes; within it all steps are odd, hence the coefficient grows. After a clipped run the elapsed odd count already exceeds the threshold, so the rest of the word passes the ballot predicate automatically. Expansion can only help it. Thus original and clipped words are simultaneously strictly coefficient-nondropping (or simultaneously fail).

Consequences: for fixed e, the full set of physical smaller-join displacements and the strict first-drop side can be classified by a finite family of e+1 run lengths bounded by O(e²), using exactly the same dual multiplication-table carry. This is a stronger structured cutoff than truncating the total word length and a useful reduction for bounded-cooling proof searches. It does not bound the number of zeros along an arbitrary orbit; that is the next obstacle.
