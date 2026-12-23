# Scalar automorphism-order decoder for arbitrary composite odd carousel towers

Circular pass 58, directory 000016 (manifest only, source cryptographic methods excluded). Pure tournament symmetry. Extends the [canonical module decoder and exact wreath order](https://github.com/eliottcassidy2000/math/commit/d502964206476bd75d8e5b9eafe1b310767479c0), and the [prime-layer leading Betti coefficient decoder](https://github.com/eliottcassidy2000/math/commit/cc83fc85a81df5c42a4ec6385cc59881fcd15198) to arbitrary composite layer sizes for a different invariant.

**Theorem.** The pair (vertex count N, ordinary automorphism group order A) uniquely determines the entire ordered size word of any homogeneous odd carousel tower with all factors ≥3. This works with repeated primes and composite factors as well. No score or homology data is necessary.

Write E_p=v_p(A). If the final (innermost) layer has size a, let P=N/a be the prefix size. Its contribution to E_p is P v_p(a), and the previous layers contribute e_p. For every odd prime p the previous contributions satisfy the universal budget
     0≤e_p≤(P−1)/(p−1).
Indeed each layer b consumes prefix product R and v_p(b)R, with (p−1)v_p(b)≤b−1, and summing R(b−1) telescopes to P−1. Consequently every candidate a≥3 dividing N must satisfy simultaneously
     P v_p(a) ≤ E_p ≤ P v_p(a)+(P−1)/(p−1)
for each p|N.

**Uniqueness of the last divisor in this box test.** Suppose a<b are two feasible candidates. P=N/a, Q=N/b so P/Q=b/a>1. For every p|a (with alpha=v_p(a)≥1), the lower bound from a and upper bound from b force
     (b/a)alpha < v_p(b)+1/(p−1).
As p is odd, 1/(p−1)≤1/2; thus v_p(b)≥alpha. Hence a divides b. Put c=b/a, an odd integer ≥3. Now v_p(b)=alpha+v_p(c). For any prime p|a,
     c alpha−alpha−v_p(c) ≥ c−1−(c−1)/(p−1) ≥ 1.
This contradicts the strict box bound above. Therefore there can be at most one candidate. An actual tower guarantees existence. Subtract P v_p(a) from each E_p, replace N by P, and repeat until N=1. This yields the exact word using only integer factorization and divisor tests, no graph isomorphism oracle. If a candidate does not exist, the data do not come from the family.

For prime layers the telescoping bound is equality after weighting by p−1: N=1+Σ_p(p−1)E_p, so A alone determines N and the word, even with repetitions. For composite layers the inequality may be strict (C9 has A=9 and N=9, whereas the prime-only scalar formula gives 5), so use both named scalars. The proof also shows why the prefix valuation budget rather than simply the largest raw valuation is sufficient in the composite case.

Replay: enumerate all ordered factorizations for every odd 3≤N≤9999. Across 69,149 words, no repeated (N, exponent vector) occurs. The exponent vector is computed directly from the wreath formula; integer box uniqueness proves the infinite claim.

Three archive roots: [prime-power deck repair Farey grid](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/deck-prime-power-repair-and-farey-grid.md), [ordered prime action factorization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/a000568-common-elementary-extraspecial-shear-prime-recursion-all-ranks.md), and [marked reserve height](https://github.com/eliottcassidy2000/math/commit/17027193ad42e6b2f2b3c7293439294aaf84396e). The integer valuation budget telescopes across the size product and separates final composite factors even when raw prime valuations overlap. No general A000568 formula, automorphism tower stabilization, or security claim.
