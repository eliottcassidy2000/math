# Parallel terminal order still decodes every input outside the dyadic range

Take a finite set of different e=2 timer primes p_i≥5 satisfying the [ordinary independence hypothesis](automorphism-tower-parallel-prime-isolated-ordinary-timers.md): p_i does not divide p_j−1 for i≠j and all required perfect-core types are disjoint. Choose their fixed minimal-field companions. The set need not lie in a common dyadic interval.

Let C=∏|J_i| be the fixed companion order and N=|G_terminal|/C the reduced terminal order. Then every height T_i is recovered from the odd valuations v_(p_i)(N), **even if those reads have cross-talk from p_j+1**. Sort the known primes p₁<⋯<p_k. The exact decoder is
```
T_i = [v_(p_i)(N) − Σ_(j>i) v_(p_i)(p_j+1) T_j] / 3 ,
i=k,k−1,…,1.
```
No factorization of N into unknown primes, composition-series reconstruction, or timing history is needed given the named primes and C.

Indeed the terminal bank on T_i affine leaves has order |AGL₂(F_(p_i))|^T_i times 2^(T_i−popcount(T_i)), because its final orbits are the distinct binary sizes and the Sylow-2 group on size 2^a has order 2^(2^a−1). The affine order is p_i³(p_i−1)²(p_i+1). All clock primes are odd. Independence excludes any cross contribution from p_j−1. If p_i divides p_j+1 for a different odd prime p_j, then p_j+1 is an even positive multiple of p_i and hence is at least 2p_i, necessarily making p_j>p_i. This gives an upper-triangular valuation system with diagonal three. Repeated prime factors in p_j+1 cause no problem: the entries are valuations, not just incidence indicators.

For example p_i=5,19 satisfies the isolation condition but 5 divides 19+1. The reads are v₁₉(N)=3T₁₉ and v₅(N)=3T₅+T₁₉; subtract the latter's known 19-clock contribution before dividing. The [diagonal decoder in a dyadic interval](automorphism-tower-e2-terminal-order-ruler-and-parallel-memory.md) is the special case with no upper-triangular entries. Importantly this is cross-talk in the **static order observation**, not interaction in ordinary Aut: the latter still vanishes under the independence hypothesis. It is different from the actual 11→5 coupling, where 5 divides 11−1 and independence fails.