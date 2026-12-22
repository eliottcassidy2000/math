# A legal Collatz word can still need linearly many states to certify no descent

Read-only source: [Principia's current frontier on finite residue-cylinder descent and carry synchronization](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md). Compare [Shannon's all-order carry-energy transfer](https://github.com/eliottcassidy2000/math/blob/e3ffa746fac27fe8b8a2a5f03f6cd4746300d55d/research/shannon-principia-zero-trace-all-order-integer-moment-transfer.md). Finite carry state for a fixed moment is a different target from exact retention of an unbounded first-drop boundary.

For the positive shortcut Collatz map, consider only parity words of the form (110)^k 0^b, k≥1, b≥0. A word is accepted if some positive integer has that prefix and stays at or above its own start throughout it. The exact language is **not regular**. For words of length at most H, with witnesses required to be less than 2^H, a deterministic one-pass finite observer needs Θ(H) states (Θ(log H) memory bits) even on this restricted family. This result is about an exact prefix classifier. It neither forbids finite sufficient certificates for other families nor excludes any infinite orbit.

## Exact arithmetic and the boundary

A start with (110)^k is precisely x=8^k m−5, m≥1: one block has this residue condition modulo eight and acts as x+5↦(9/8)(x+5); iterate. Each odd shortcut and completed block increases the value along this prefix except for the internal halving, whose endpoint is still above the previous block boundary. The spill after k blocks is y=9^k m−5. The next b steps are all even exactly when 9^k m≡5 mod 2^b. For b=0 this places no further restriction. During these halvings the path decreases, so the final point tests the entire cooling strip. Its difference from x, multiplied by 2^b, is
```
 (9^k−8^k 2^b)m + 5(2^b−1).
```
Let λ=log₂(9/8). If b≤floor(λk), the coefficient of m is positive, and the least positive solution m≤2^b gives a no-drop witness <2^(3k+b). If b≥floor(λk)+2, the coefficient is negative with magnitude at least 8^k 2^(b−1), which exceeds 5(2^b−1) for k≥2. For k=1 the same conclusion follows directly from 8·2^b−9>5(2^b−1) for b≥2. At the one remaining b=floor(λk)+1, the coefficient is negative, so testing the least positive solution m is necessary and sufficient; larger m only worsens it. Thus the maximum legal no-drop cooling length B(k) is either floor(λk) or floor(λk)+1, with the exact choice given by a single modular inverse and integer inequality.

## State lower and upper bounds

Take all positive multiples of 12 up to H/(3+λ). If k<l are from this list, append the same suffix 0^floor(λl) to the two prefixes (110)^k and (110)^l. The latter is accepted and has a witness <2^H. In the former the requested cooling length exceeds B(k), since 12λ>2. Both queried words still have length at most H. Thus these prefixes must occupy distinct deterministic states. This proves the linear lower bound and, with no horizon, gives infinitely many pairwise distinguishable prefixes. For the matching upper bound, track k and position inside a block until the first extra zero announces cooling. At that point jump to a countdown of B(k)−1 and reject on its exhaustion. A finite observer for horizon H needs only O(H) such states. If it accepts, the least representative still supplies a witness below 2^H.

## Three old mechanisms, used as tests

1. [A203069's least-strong-enough collar probe](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/research/a203069-adaptive-marked-collar-probe-menus.md) suggests minimizing in the same admissible class. Here monotonicity in m at the boundary makes that an exact test, not a heuristic.
2. [Golay's two incompatible 55|34 cuts](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/euler_golay_89_coboundary_and_two_canonical_55_34_splits_20261212.md) show why the same summary need not preserve the marked read. Here syntax recognizes every (110)^k with a fixed guard, while a suffix distinguishes their arithmetic survival states.
3. [The quadratic branch-collision exclusion](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/rational_branch_collision_20261130/README.md) supplies the separating-test viewpoint: do not count chart labels alone; exhibit a named test at which proposed identifications fail. The suffix 0^floor(λl) is that test, simultaneously legal in both parity cylinders as a word but not survival-preserving in both.

The exponent twice is 81/64, so this cuts across the growth scale of Principia's signed subsystem without identifying its ternary digits with this restricted positive language. The marked coordinate one must retain here is the length of the ascent, not merely which modular table or finite carry cell is active.
