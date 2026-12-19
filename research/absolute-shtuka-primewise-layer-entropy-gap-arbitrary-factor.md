# Independent prime layers can exceed the optimized transport by an arbitrary factor

[Hadamard's four-coordinate example](./absolute-shtuka-source-height-primewise-layers-break-entropy-cap.md) shows that optimizing the supported entropy transport does not rescue independent primewise layer choices. The same phenomenon has arbitrarily large asymptotic ratio on one fixed ordered matrix shape: for any fixed k≥2 and k designated primes, there are boards whose independently selected defect charge is at least k log L+O(1), while the **optimized** entropy budget is log L+O(1). Here L grows and all constants may depend on k and the designated primes. This refutes rank-only independent gluing in the classical comparison, not the source height axiom.

## The Boolean matching board

Index N=2^k coordinate axes by ε∈{0,1}^k. Choose positive powers a_i=p_i^(e_i) of k distinct primes, superincreasing and with all a_i between L and C_k L. This is possible by first choosing the smallest p₁ power at least L, then the next powers strictly greater than the sum already chosen; the finite product of the chosen primes bounds the fixed growth factors. Put t_ε=Σ_i ε_i a_i. These numbers are distinct and lie in [0,S] with S=Σ a_i=O_k(L).

Use the same ordered packet [I_N | 1 | t]. A layer omits a pair of axes and keeps the two added columns; its retained determinant has absolute value |t_ε−t_δ|. For the i-th prime, select a uniform edge of the coordinate-i matching of the Boolean cube. Every coordinate has probability 2/N of being omitted, so all k laws have the **same** rank increment vector: identity masses 1−2/N, added column masses one. The i-th law has exact p_i-price log a_i since each chosen difference is ±a_i. Independently selecting the prime laws therefore gives Σ_i log a_i=k log L+O_k(1). These k laws need not maximize each prime, which would only increase the independent bill.

## Uniform upper bound for every supported transport with those masses

On a row indexed by ε the only allowed nonzero positions are its own identity entry, the all-ones column, and the t column when t_ε≠0. The identity entry is forced to have mass 1−2/N because no other row uses that identity column. The remaining two positions have total mass 2/N. Hence the sum of row entropies is at most
```
N·h(2/N)+2 log 2,
h(u)=−u log u−(1−u)log(1−u).
```
All entries in the first N+1 columns have absolute value one on the allowed support, and the last column has total mass one. Its weighted log term is at most log S. Consequently every supported transport has score ≤log S+N h(2/N)+2 log 2=log L+O_k(1), including the maximizer. Feasible transports exist by averaging the Gibbs measures of one common matching law; the same law gives a lower bound log a_i for its row score, by the ordinary height comparison. Thus the optimized score really is log L+O_k(1).

Also every common layer law has total all-prime determinant charge at most log S, because every individual retained determinant is at most S. This last statement includes any extra primes, unlike the [designated-prime simplex construction](./absolute-shtuka-fractional-layer-prime-simplex-obstruction.md), which instead describes the exact feasible valuation vector for its chosen primes. Both constructions keep one marked matrix and the same fractional mean increments throughout.

In the [conditioned matching interpretation](./absolute-shtuka-source-height-optimal-transport-conditioned-matching.md), entropy exactly prices independent-row collisions on one support; it cannot create a common layer where the primewise selection has discarded it. The [original-column order gap](./absolute-shtuka-source-step-defect-order-and-marked-global-gap.md) concerns a different obstruction with deterministic orders. The [four-state XOR overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/rule90-four-state-overlap-gram.md) suggests keeping each coordinate matching separately, rather than inferring it from its vertex masses.
