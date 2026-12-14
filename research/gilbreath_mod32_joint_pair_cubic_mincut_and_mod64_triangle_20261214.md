# One min-cut covers the joint mod-32 wall, but at mod 64 the pair graph has a triangle

The [mod-16 full-cone matching](https://github.com/eliottcassidy2000/math/blob/5864f422dd87594ba444493f8c0333998ea3a49a/research/ramanujan_gilbreath_mod16_all_layer_bipartite_certificates.md) prices pairs. The [mod-32 three-layer construction](https://github.com/eliottcassidy2000/math/blob/836c55c92f3da2a281132bf8235070ee2cf53772/research/ramanujan_gilbreath_mod32_pure_cubic_and_three_layer_cut.md) prices the extra triples alone. **One vertex-capacitated cut actually prices both simultaneously**, at any given frozen comparison board and for any vector of named source outputs. At the next precision the simple layer reduction fails even for pair constraints.

## Shift to the supplied board

Keep a complete reference comparison board x, flat or not. Expand in flip bits relative to x with the known signs absorbed into the path weights. For an ordered chain of r marks the coefficient of its product is

    2(−2)^r · P_g B_gh … B_ik S_k,

where P, B and S are now signed integral path sums at x; choose the endpoint-inclusion convention consistently so that the intervals partition each path. P is the path sum into the gate, B is an intervening path sum, S is the vector of remaining source sums, with the common factor 2 stripped off. This follows by summing paths through the marked gates and expanding the product of their sign multipliers. A term with marks on incomparable gates is zero. The signed path sums have the ordinary unsigned Pascal parity, but at higher precision their valuations can differ.

Fixing selected read bits to their values on x sets their flip variables to zero. Uniqueness of Boolean multilinear coefficients (integer inclusion–exclusion works modulo any power of two) says that this certifies a constant exactly when every nonzero support is hit. First pay and delete the compulsory vertices: precisely the gates with nonzero singleton coefficient.

## Joint cut, not two cuts

Modulo 32, on a remaining vertex let p=v₂(P) and s=min_coordinate v₂(S), with v₂(0)=∞. Since the singleton was not compulsory, p+s≥3. Partition the surviving gates:
- **Senders:** p≤1 (then s≥2).
- **Receivers:** s≤1 (then p≥2).
- **Relays:** p≥2 and s≥2.

These sets are disjoint. A live pair g<h has p_g+v₂(B_gh)+s_h≤1, so it always goes from a sender to a receiver. A live triple has odd initial prefix, odd final suffix in at least one register, and both bridges odd. Its endpoints are a sender and a receiver. If the middle gate is a sender, the middle-to-receiver pair is already live, since its prefix has order at most one and the bridge and final suffix are odd. If the middle gate is a receiver, the sender-to-middle pair is already live for the same reason. Thus every triple not dominated by a pair has a **relay** for its middle gate.

Put all live pair edges directly from senders to receivers. Put an edge from a sender with odd P to a relay when their bridge is odd, and an edge from a relay to a receiver with odd suffix when their bridge is odd. Attach a super-source to senders and receivers to a super-sink. These are all the edges. Every source-sink route is exactly a live pair or a live triple; every algebraic support is either included or is dominated by one included pair. In particular no spurious route can switch between the pair and triple networks: the relay is disjoint from both end classes. Retaining triples that also contain their endpoint pair does not change the cut.

Split each gate into an in/out edge with its read cost and give the edges above capacity greater than the sum of all gate costs. A single minimum cut, plus the compulsory read cost, is the exact minimum certificate for **both** degrees. This is an offline known-board certificate, not an adaptive query bound.

## First precision where pair bipartiteness can fail

At modulus 2^(q+2) with q≥2, a surviving pair requires p_g+v₂(B)+s_h≤q−2 and a surviving singleton at neither end means p_h+s_h≥q. Thus along a directed live pair p_h≥p_g+2. Coloring by floor(min(p,q)/2) uses at most floor(q/2)+1 colors. In particular pairs are still bipartite at mod 32, independently of the triple argument.

At mod 64 the bound of three colors is attained on a flat cone of depth 18 with a unit gauged source at address 5. Leave only (2,0), (9,2), (16,3) free. The three singleton path coefficients before multiplication by −4 are 4368,3024,560, all divisible by 16. The three pair coefficients before multiplication by 8 are 1764,364,252, each 4 modulo 8. So no singleton is compulsory at the flat board but each pair is live, making K₃. This rules out the same sender/receiver matching reduction at mod 64; it does not give a complexity lower bound for other algorithms.

## A pure cubic locally around an actual prime board

For a comparison-grounded counterpart to the [aggregate prime cubic alias](https://github.com/eliottcassidy2000/math/blob/ff578f18d692313873499ec4207ed949d472957c/research/gilbreath_mod32_cubic_prime_alias_and_all_orders_20261214.md), start with these consecutive primes:

    1039,1049,1051,1061,1063,1069,1087,1091,1093,1097,1103,1109,1117,1123,1129.

Use the depth-13 full-gap cone and the single source at index 5 (full gap 18). Freeze the actual comparison signs, taking + on ties at unmarked gates. The three strict comparison gates (1,0),(4,3),(10,3) in backward layer order have signs (+,−,−). Keep all other signs fixed. The named transport from source 18 stays 18 mod 32 on each proper subset of these three flips, and becomes 2 mod 32 only when all three are flipped. Thus the restricted function at this actual starting board is 18+16 x₁x₂x₃ mod 32, with no individual or pair terms. The three flips are **frozen alternatives**, not seven asserted additional prime patterns. Unmarked ties make the chosen comparison convention part of the fixture.

Replay: list primes in the displayed interval by trial division, build signed comparisons by subtracting neighboring entries in each absolute-difference row, then propagate starting adjoint coefficient [1] backwards under each of eight settings. A sign σ sends coefficient c to −σc on the left parent and +σc on the right parent. Multiply the final coefficient at index 5 by 18 and reduce mod 32. The symbolic cut theorem is independent of this finite fixture. No statement here controls the integer height, parity runs, or the left edge of the actual infinite prime wall.
