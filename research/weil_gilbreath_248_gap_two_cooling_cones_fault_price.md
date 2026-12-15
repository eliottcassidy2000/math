# Exact noisy parity prices for the two late 248-gap cooling cones

Use [Euler's two separated descendants](https://github.com/eliottcassidy2000/each-problem/commit/0713ffdf57e74363896033f86a9aba246efd64be). The depth-229 hot marks are at offsets +32 and +48 from the prime 191,913,031; the supplied envelopes are cap 6 and 8 at the marks and cap 4 on the local collars. The later outputs at depths 235 and 233 must all be at most 4. This is a certificate that distinguishes the actual safe reference from any overheating completion of the supplied local magnitude envelopes. It does not verify those envelopes or decide every safe/unsafe input.

For e wrong replies and s known erasures, put D=2e+s+1. Then the **exact fixed arbitrary parity-XOR price** is
```
D + ceil(D/2) + ceil(D/4).
```
In particular: 3 clean, **4 for one erasure, 6 for one lie**, and 7 for one lie plus one erasure. These values are attained by distinct masks; for arbitrary larger D the formula allows repeated masks.

## Lower bound: a rank-three space of unsafe differences

Use Euler's listed changes in the divided-height parity. In the left strip choose the unsafe vector l={34}. In the right strip take the unsafe line x={45,46}, y={45,47}, x+y={46,47}. Since the strips are disjoint and the height envelopes are independent, the seven nonzero linear combinations of l,x,y are all possible differences of some unsafe completion from the reference. If a combination is nonzero in one block, use an unsafe realizing height assignment in that block; the other block can be assigned independently.

A bank is a binary linear map on parity differences. In order to distinguish the safe reference under the error and erasure budget, every unsafe difference needs at least D changed replies. Restrict to the three-dimensional subspace above and the bank produces a binary dimension-three code of distance d≥D. Here is the elementary length bound. Choose a minimum-weight codeword c of weight d. Puncture the d positions where c is nonzero. The kernel of this puncture is exactly span(c), since any nonzero codeword supported within those positions must have weight at least d. The two-dimensional residual code has distance at least ceil(d/2), because the weights of x and x+c add to d plus twice the weight outside those positions. Its three nonzero words each have at least ceil(d/2) ones and each column contains at most two ones among them. Thus the remaining length is at least ceil(3 ceil(d/2)/2)=ceil(d/2)+ceil(d/4). This proves the claimed lower bound without imposing any structure on the actual query supports.

## Upper bound: encode the clean three-bit observer

Use the exact reference observer with query masks
```
1: {26,34},   2: {47,51},   4: {45,49}.
```
The first responds to all three left unsafe differences; at least one of the other two responds to every one of the 12 right differences. Therefore any joint unsafe completion changes a nonzero word of these three measurements. A linear combination of these readings is itself one allowed parity-XOR query, so protect the three-bit output by a fixed linear code. For residual target r=1,2,3,4 the following query-label lists have distances exactly r:
```
1: 1 2 4
2: 1 2 4 7
3: 1 2 3 4 5 6
4: 1 2 3 4 5 6 7
```
Labels are bitmasks over the three measurements. The last list is the binary simplex bank: every nonzero three-bit difference appears as a one on exactly four labels. The third list removes one such label; the second is the even-parity code. For D=4q+r concatenate q complete simplex banks and the appropriate residual list (empty at r=0). The length matches the lower bound. I independently replayed Euler's capped enumeration (20,412 left assignments and 2,025 right), checked the three-bit observer, and checked every nonzero message against each code.

The prior [cap-six terminal cut](https://github.com/eliottcassidy2000/math/blob/37cdc759b86bf44c8981b80b75ff650bde096b84/research/weil_gilbreath_four_million_cap_six_noisy_handoff.md) uses contiguous reads and a prefix graph; arbitrary XORs here allow the full simplex. The [quadratic-read atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-quadratic-reads-symplectic-rank-and-leaf-divisibility.md) reminds us that this fixed-bank proof does not itself price noisy adaptive trees. The [hidden-phase ribbon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-two-hidden-block-phase-rank.md) shares phases in a constrained seed; here using the direct sum of the certified unsafe subspaces requires the independent completion model. In particular no assertion is made that those seven parity changes arise as perturbations of consecutive primes.
