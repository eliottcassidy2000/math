# Rule 30: the signed pair transfer counts every mixed period drop

Euler's [synchronized erosion](./euler_rule30_period_drops_synchronous_erosion_20261212.md) identifies the binary phase flip at the end of a mixed period chain. Count those flips without enumerating entire rows: propagate one *unordered pair* of reverse states and attach its permutation sign. This gives an exact formula for the number of outputs whose minimal spatial period drops, at every circumference.

## The reverse automaton and its exterior read

For Rule 30, knowing the output bit (b) and the two right-hand input bits (a,c) determines the left-hand bit (b\oplus(a\lor c)). Reading from right to left and numbering the state by (2a+c), the transition arrays are
`f0=[0,2,3,3]`, `f1=[2,0,1,1]`. A labeled row at width (n) has one preimage per fixed state of the corresponding word map. For a mixed word, cut its circle to read 0 then 1: (f_1f_0=[2,1,1,1]) has rank two. Moving the cut preserves the cycles and their lengths, since the prefix map bijects the cyclic states of the two cut maps. Thus a mixed word has one or two fixed states, or exactly one two-cycle and no fixed states. Constant output zero has two cyclic fixed states; constant output one has a single three-cycle.

For each input symbol carry a pair of distinct states to its image pair, discard collisions, and mark an inversion with a minus sign. There are six pairs. Pair 13 has no incoming edges and 23 no outgoing edges. On the surviving order 01,02,03,12 the ordinary and signed transfer matrices are
```
U = [[0,2,0,0], [0,0,1, 1], [0,0,1, 1], [1,0,0,0]]
V = [[0,0,0,0], [0,0,1,-1], [0,0,1,-1], [1,0,0,0]]
```
The signed transfer is the sum of second exterior powers on the full pair space, restricted for trace computation. Taking half the trace difference counts returning pairs whose two states swap. Each mixed word contributes one or zero, and constants contribute zero (even after repetition). In particular the two distinct letters from 01 coalesce into the same unsigned transition; they cancel in the signed transfer. Neither read alone records the number of negative loops by a local inspection.

## Exact law

Let (T_n) count mixed labeled words of length (n) that have no preimage at width (n). The preceding argument gives (T_n=(\operatorname{tr}U^n-\operatorname{tr}V^n)/2). Direct determinants give `det(I-zU)=1-z-2z^3` and `det(I-zV)=1-z`. Logarithmic differentiation yields
```
sum(n>=1) T_n z^n = z^3(3-2z) / ((1-z)(1-z-2z^3)).
```
At width (n), among mixed labeled outputs, the number with two preimages is (T_n-3[3\mid n]), and the number with one is (2^n-2-2T_n+3[3\mid n]). Indeed half the trace sum gives (T_n+1) positively returning pairs; remove the one from the zero word and the three from the one word when (3\mid n).

Write (A_p) for the primitive labeled transposition targets of minimal period (p). Raising a transposition to an odd power preserves it and raising it to an even power kills it. A mixed return with no transposition cannot create one by powering. Therefore
```
A_p = sum(d|p, d odd) mu(d) T_(p/d).
```
There are (A_p/p) such necklaces, starting at (p=1): `0,0,1,1,1,2,3,4,6,10,15,23,37,58,91,146`. For a mixed output with primitive transposition at width (p), the two reverse phases give parents of *exact* period (2p) on every width divisible by (2p), and no parent on other multiples of (p). The exact period follows because the parent's period must be a multiple of (p), and the two seam phases alternate. Consequently on width (N) there are exactly `sum(2p|N) A_p` mixed outputs reached by a genuine period drop and twice as many parents exhibiting that drop. This excludes the constant-output sector.

If (\rho) is the real root of (x^3-x^2-2), the two nonreal roots have modulus (\sqrt{2/\rho}). Thus (T_n=\rho^n/2+O((2/\rho)^{n/2}+1)) and (A_n=\rho^n/2+O(n\rho^{n/3}+(2/\rho)^{n/2}+1)). On even widths the mixed drop count is asymptotic to (\rho^{N/2}/2), since the other contributing periods are at most (N/4). Odd widths have no mixed drop.

## Archive routes

- [Closed-walk census and Witt transform](https://github.com/eliottcassidy2000/math/blob/123ce1a4cfb0365edc87f27f61867a430288890e/00-navigation/SESSION-LOG.md): the primitive extraction changes to odd-divisor inversion because the monodromy is order two.
- [Trace-clock Smith carry transfer](https://github.com/eliottcassidy2000/math/blob/267fb54674f42bf7fcd1bdb69ce54cf55d04c165/05-knowledge/results/hardy_trace_clock_all_degree_smith_carry_20261212.md): keep the small carry state on the overlap instead of reconstructing a row.
- [Non-backtracking Berggren branch character](https://github.com/eliottcassidy2000/math/blob/4950589d056a64f8807774cf7da893dcafcd63a0/05-knowledge/results/berggren_nonbacktracking_branch_character_sieve_levels_20261026.md): carry the sign before summing paths so a phase flip remains observable.

This is an exact law for the finite periodic rows, not a claim about aperiodic Rule 30 dynamics. The dictionary is transport first, then exterior read: the latter extracts the permutation on the surviving pair without requiring either phase separately.
