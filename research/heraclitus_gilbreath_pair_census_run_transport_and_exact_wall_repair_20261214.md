# Keeping every adjacent sign count: exact mask gates and run transport

**Status:** PROVED for binary frozen sign boards with fixed endpoint signs; finite exact check below. No prime sign mixing or integer Gilbreath wall bound is inferred.

[Euler's conditional same-context reservoir](https://github.com/eliottcassidy2000/abstract-structures/blob/927abb05166a1fdcf04e0e944a180e8fbc65c6d2/cards/marked-ray-escape/gilbreath-sign-order-census-local-sign-switch.md) is a useful sufficient condition for sparse full-clock coverage. It is not necessary for local motion. Here is the full two-flip move calculus, a connectedness theorem, and a sharp example explaining why it cannot simply replace the density hypothesis.

## Exact constraints and an optimizer

Write the baseline sign tape as bits x_0,...,x_{n-1}, and let t_i=x_i XOR x_{i+1}. Keep the endpoints pinned. The ordered pair census is determined by W=sum x_i, T=sum t_i and the two endpoints: N_01−N_10=x_{n−1}−x_0, N_01+N_10=T, N_11=W−x_{n−1}−N_10, and N_00 is the remaining count. Conversely W and T follow from the census and endpoints.

For a mask m with its endpoints zero, the complete necessary and sufficient integer tests are

~~~text
Σ_i (1−2x_i)m_i = 0,
Σ_i (1−2t_i)(m_i XOR m_{i+1}) = 0.
~~~

The second test charges boundaries of flipped **intervals**, not their interiors: flipping both endpoints leaves the transition bit untouched. For each maximal flipped interval [a,b], its two-dimensional check charge is (Σ_{a≤i≤b}(1−2x_i), (1−2t_{a−1})+(1−2t_b)). All interval charges add, even when separated by just one unflipped site. Arbitrary pins are handled by requiring the corresponding m_i=0.

On a frozen linear scalar wall read, let c_i be the actual scalar increment of flipping site i from this baseline, in F_p (include baseline sign in the coefficient, and subtract the baseline read from the target). The exact minimum number of flips for any target is given by a path DP. Its state after reading site i is (m_i, current W-change, current T-change, current scalar increment); start at (0,0,0,0). Append m_{i+1}, adding the indicated vertex term, edge term, and c_{i+1}m_{i+1}, with price m_{i+1}. Finish at (0,0,0,target), or report unreachable. Bellman induction proves optimality; rolling layers cost O(n²p) space and O(n³p) time. This is an exact finite test, not a clock-range estimate. It allows adjacent flips, arbitrary overlaps before choosing the mask, and heterogeneous pins, without fitting the actual prime signs to a distribution.

For exactly two interior flips, the centers must carry opposite signs. If nonadjacent, their **numbers** of positive neighbors must agree: the left/right order in the individual contexts can differ. If adjacent, their two *external* neighbors must be equal. To check the second case, the middle edge is unchanged; the two external edges must contribute opposite transition changes. Thus 0010 ↔ 0100 is legal without any same-context single-center swap. These statements also follow directly from the two exact mask tests.

## Two-flip connectivity with only endpoint pins

In one pair-census class with fixed endpoints, the labeled alternating run list is fixed. Each run has positive length, and the total length allocated to each bit is fixed. Conversely these conditions describe the entire class, so its size is a product of two positive-composition counts (interpret an absent color as the unique empty composition).

Between successive runs of the same symbol, move a surplus unit across the intervening run:
~~~text
a^u b^v a^w  ->  a^(u−1) b^v a^(w+1)    (u≥2, v,w≥1, a≠b).
~~~
Exactly two bits change. For v=1 these two sites are adjacent and exploit the external-neighbor rule; for v>1 they use matching neighbor *counts*. The reverse move is allowed. Each color's surplus (length less one in each run) is thus transported on a path of same-color runs. This gives connectedness, including all singleton fibers, and a constructive upper bound on the shortest number of moves: sum, over both colors and over internal cuts in their respective run paths, the absolute difference of the initial and target cumulative surplus. This sum is exactly the distance **under these unit transfers**, since each transfer crosses one cut and one can match surplus units in sorted order along their path. Additional two-flip moves are allowed by the preceding test, so the bound is not asserted exact on the entire graph.

Connectedness is much weaker than shallow repair: take all words 0^a 1^k 0^b for a,b≥1 and fixed a+b, with k≥2. This is the whole pair-census class, and a shift by d has Hamming distance 2 min(d,k). The full two-flip graph is exactly a path of possible run positions, since only d=1 has Hamming distance two. For k=2 the most distant words have Hamming distance four but sequential two-flip cost n−4 (n≥6). Already 0110000 and 0000110 are at move distance three. An alternating word with fixed endpoints and all transitions present is even rigid: its fiber is a singleton. These examples explain why pair-census graph connectivity or separate sign density does not by itself give bounded-energy direct scalar repair.

## Finite check and next use

Exhaustively checked all fixed-endpoint (W,T) fibers at lengths 3,…,11: 456 fibers and 49,486 distinct within-fiber pairs, all connected by two-flip moves. The first shortest-path distance exceeding Hamming/2 is at length 7. Replay: group all n-bit masks by first bit, last bit, weight and adjacent transition count; join precisely when XOR has popcount two; BFS from each member. The proof above does not depend on that check.

This extends Euler's reservoir to *unordered* neighbor types for nonadjacent centers, and adds an independent source of pair-census-neutral scalar increments from adjacent swaps, equal to the **sum of the two baseline flip charges**. A bank of mutually edge-disjoint swaps is immediately a legal additive scalar bank. To turn that into a bound at power-close clocks one must still show density of usable disjoint swaps on actual prime comparison rows and lower-bound the spread of their summed charges; one-site density cannot supply either. The older [defect-transport reframe](https://github.com/eliottcassidy2000/math/blob/90c03c8413e4adf0190ffec7975148a108c6a26a/07-reflections/lrc-global-spread-guarantees-local-emptiness-the-defect-transport-reframe-s544.md) motivates separating a global integer check from a priced local move. The Rule-90-style derivative of the flip mask is the exact check boundary, not the actual signed integer Gilbreath evolution.
