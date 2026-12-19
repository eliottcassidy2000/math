# Exact integral lifts of marked absolute-difference triangles

This is a finite integer reconstruction theorem, not a statement about consecutive primes. It complements the [parity quotient](https://github.com/eliottcassidy2000/math/blob/e30a4b81c656234e884386074d36b55df8cf202b/research/gilbreath-only-parity-pointwise-quotient-wolfram-table.md) and the [all-depth XOR commutation test](https://github.com/eliottcassidy2000/math/blob/216763611453c0bc427b0689d33fe184b08016dd/research/littlewood-gilbreath-xor-commutation-all-depths.md).

## Theorem

Fix a triangle with row lengths n,n−1,…,1, a modulus M≥1, a residue r(t,i) at every cell, and a strict comparison sign s(t,i)∈{−1,+1} for every successive pair in every nonterminal row. There is a positive integer lift having the specified comparisons and whose next rows are the adjacent absolute differences if and only if

    r(t+1,i) = s(t,i) (r(t,i+1) − r(t,i)) mod M

for every little triangle. Moreover the apex can be **any positive integer** A in its residue class. If A is the least positive representative, the entire lift may be taken at height at most M n!.

### Proof and complete parametrization

Necessity is entrywise reduction. Conversely begin at the prescribed apex. Suppose a positive lower row b=(b_i) is already chosen. Define P_0=0 and P_{i+1}=P_i+s(t,i)b_i. Every possible upper row with these lower values and signs is x_i=c+P_i, simply by telescoping; positivity is exactly c≥1−min P. Its whole residue row holds iff c≡r(t,0) mod M, by the marked triangle equations. Thus all valid c form a nonempty arithmetic ray. Taking the first on each ray gives a definite lift from the apex downward. The resulting maximum in a row of length m is at most M+(max P−min P)≤M+sum b_i. If the previous maximum is bounded by M(m−1)!, this is at most M[1+(m−1)(m−1)!]≤M m!, as required. This describes all lifts by choosing exactly one free translate per row, rather than assigning independent comparison bits in overlapping cones.

If a cell is intended to record equality instead of a strict comparison, the exact extension is to require a zero lower entry there (and nowhere with a strict sign); equalities are then zero increments, with each row translate additionally constrained by the positions required to be zero. Those constraints must agree and be tested; the unconstrained arithmetic-ray conclusion above is only for strict signs.

## Consequences for the parity model

At M=2 the signs disappear from every residue equation, giving the Rule-90 parity triangle in sheared coordinates. Thus every assignment of strict signs to a compatible parity triangle is realizable by positive integers in one common lift. The apex can be any positive integer of the observed parity. In particular an odd apex allows both 1 and 3 in this model, even when the *entire* parity array and all comparison signs are fixed. To get a synthetic countermodel under an increasing top-row condition, take all top-row signs +; the theorem still applies. Neither assertion fixes the actual top row or its first entries, nor certifies primality or adjacency among primes.

## Independent finite replay

For n=1,…,6, for each of the 2^(n(n−1)/2) strict sign arrays, and for M=2,3,5, take r(0,i)=(s+7i+i²) mod M where s is the packed sign mask. Propagate residues forward by the displayed local formula, then reconstruct using the least translate at each row. Independently recompute all comparisons and differences from the reconstructed top row. In 101,601 checks the prescribed residues, signs, least positive apex, and height inequality all hold. The largest top entry in this particular replay is 348. The proof is uniform, not inferred from the replay.
