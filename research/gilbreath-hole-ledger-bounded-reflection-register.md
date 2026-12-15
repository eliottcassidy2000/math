# The frozen Gilbreath hole ledger has a finite reflection register

Start from the [moving-ceiling defect invariant](https://github.com/eliottcassidy2000/each-problem/blob/fb2c97d89a49cb79567296e3825b6f35b44d973f/gilbreath/right-edge-hole-distance-and-frozen-ceiling.md). Let W_b be the bit at deficit b from the current maximum accepted half-gap B, with 1 meaning hole. Start B=1 with word 00. Each fold center a appends a bits to the word in increasing deficit order. Old bits never move. The new segment at B+s, 1≤s≤a, reads W_(B−s) for s≤B and 1 otherwise.

## Exact bounded-driver compression

Suppose all later a≤A and start once B≥A. Keep just the newest A+1 bits in order of distance j from the *end of the ledger*, u_j=W_(B−j). The next register is exactly
```
u'_j=u_|j−a|,     0≤j≤A.
```
For j≥a this is old position B−(j−a); for j<a it is the reflected position B−(a−j). The newly emitted bits, in order, are u_1,…,u_a in the old register. Thus one compact named register generates every later deficit, including exact interior holes. A much older bit can be recovered using the recorded frozen prefix or its already emitted block; it does not feed back into the register.

## A repeating center word has eventual spatial period at most twice its total weight

For a repeated word a_1,…,a_m of total W>0, sample the register after each whole word. The action on addresses is T=F_(a_1)∘⋯∘F_(a_m), where F_a(j)=|j−a|. This is a 1-Lipschitz self-map of the finite integer interval [0,A]. On all its cyclic points it is a single isometry: distances along simultaneous forward iteration are nonincreasing and return to their original values. So its cyclic action is either the identity or one reflection. The transient before reaching it is at most A−1 for A≥1: if W is odd, T swaps parity so every cycle has at least two points; if W is even, T preserves parity, giving depth at most floor(A/2) via separate orbit counts (A=1 is immediate). It follows that the infinite emitted hole word, after at most (A−1) repeated blocks, consists of one repeated block of width W or a repeated pair of total width 2W. Compute T on A+1 indices and iterate each index by powering or cycle reduction. Once the transient is over a single quotient and remainder give the count of holes in any number of full blocks, retaining their exact phase for membership queries.

The address transient cannot be improved in general: the actual word (A,A−1) gives T(j)=|j−1| and address A takes A−1 steps to reach the two-cycle. This is sharp for the address map, not a claim that every permitted prime prefix realizes the worst bit register. An ordinary capped-gap bound does not imply a periodic driver on the actual right edge; in particular this does not show that true primes avoid a hole.

## Relation to the earlier cooled prefix result

The [dyadic cooling result](https://github.com/eliottcassidy2000/math/blob/0ff511455718070268ae04dabb96451a784c85cf/research/gilbreath-cooled-prefix-dyadic-period-and-rule90-time.md) used one-dimensional nonexpansiveness on *integer heights*. Here it acts on *addresses*, even after an actual fracture has made the set noninterval. The two semigroup operations must not be conflated. The register is also exactly unlike an unmarked aggregate: the second fragment is a reflection of named prior bits, not just its number of holes.

A replay of 1,800 bounded words with warmed-up finite prefixes, including fractured starts, checked 227,323 register coordinates against the direct ledger expansion and confirmed the two-block period after the transient.
