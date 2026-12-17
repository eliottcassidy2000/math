# Prime-power Pell fibers have a binary component law after compression

Combine [the local prime-power fiber law](https://github.com/eliottcassidy2000/math/blob/88c4913da79d0c3353d7d8689d4f48b115fa41af/research/hardy-collatz-pell-square-shadow-all-prime-power-fibers.md) with [the prime-field component rule](https://github.com/eliottcassidy2000/math/blob/fa255ff9fc56c326288136c1a04c44bbdc340709/research/ramanujan-collatz-linked-reflection-fibers-exact-component-law.md). Fix an observed exponent e, bank primes p≥7, observation precisions A_i, and an optional compatible mark modulo M.

Every local fiber is the pullback of one or two classes modulo an effective divisor l_i of the full clock L_i. At the effective moduli the binary graph applies unchanged. If c components survive, the number of addresses in the raw joint clock is exactly

    2^c · lcm(M,L_1,…,L_s)/lcm(M,l_1,…,l_s).

The lcm ratio is a shared lift factor, not a product of local fiber sizes.

## The effective local clock

With notation m,s,c0,r and L from the local law:

| Reflection / phase | Effective modulus | Centers |
|---|---|---|
| No reflection mod p | L | e |
| Truncated r<s, A≤r | m | e and c0−e, discard duplicates |
| Truncated r<s, A>r, nonfixed phase | L | e |
| Truncated r<s, A>r, fixed phase | m p^max(0,A−s−r) | e |
| Liftable, nonfixed phase | L | e and c−e |
| Liftable, fixed phase, N≤2δ | m p^ceil(N/2) | e |
| Liftable, fixed phase, N>2δ | m p^(N−δ) | e and c−e |

In the last two rows N=max(0,A−2s) and δ is the p-adic distance valuation between the two centers in the fixed phase coordinate (∞ if they coincide). The valuation condition is v_p(k−a)+v_p(k−b)≥N for centers a,b at distance valuation δ. If N≤2δ, the single ball mod p^ceil(N/2) around a suffices; outside it both valuations are equal and sum to less than N. If N>2δ, passing requires one of the two valuations to exceed δ, with the other exactly δ. This gives two disjoint balls mod p^(N−δ). The other rows follow directly from the single and reflected valuation laws.

Pairwise CRT compares binary decisions at gcd(l_i,l_j), allowing independent moves, forcing the same flip, or disabling one or both. The compatible mark only disables flips. CRT then gives 2^c reduced residues, each with exactly the displayed common lift count.

Example: at p=13121, A=2 and fixed phase e≡3791 mod 6561, L=6561·13121 and l=6561. There are 13,121 lifts in isolation, but adding a mark modulo 13,121 leaves exactly one. This is outside the actual e≡1 mod 3 veto lane (3791≡2 mod 3), so it does not assert a new live veto ambiguity.

Archive lenses: [marked-divisor reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-divisor-resolvent-bank-digit-redundancy.md) retain only live digits, [shared-degree capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/joint-residue-degree-ramification-capacity.md) avoids counting a common resource twice, and [effective-count parity charts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/effective-count-reflection-balancing-convex-parity-charts.md) keep the binary choice after eliminating a different parameter. This compresses already specified observations and does not extend the width-84 inverse exclusion.
