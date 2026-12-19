# The signed Gilbreath apex: exact coefficient fibers and top-pin budget

This turns the [full signed triangle lift](https://github.com/eliottcassidy2000/math/commit/b241846a9f6e0f4fc9c5924f3a2a726a4e005017) into a question about which named **top entries** matter. It concerns synthetic integer triangles with strict comparisons; primes and prime adjacency are not imposed.

For top width n=d+1≥2, fix the strict comparison signs. Within the resulting open cone of top rows, the apex is a linear form w·x, with integer coefficient vector w. Define w₀ as the coefficient vector when all differences are orientated right minus left. Modulo two, w=w₀ is the Pascal row: its generating polynomial is (1+z)^d.

## Every compatible mod-four coefficient vector occurs

Precisely all vectors with that Pascal parity and coefficient sum zero modulo four are possible for w mod four. Moreover, independent fair choices of comparison signs make these vectors equally likely.

To see this, expand w from the apex backward by splitting each coefficient into two opposite terms in adjacent positions. Relative to w₀, flipping a sign changes a downstream coefficient contribution by a multiple of two. So modulo four the simultaneous effect of several flips is the sum of their independent single-flip effects (every mixed term contains a factor four). At a splitting depth j from the apex, a flip at position i has zero effect if the coefficient at that position is even. For an odd coefficient its effect divided by two, viewed as a binary polynomial on the top row, is z^i(1+z)^(d−j): one split from the current coefficient and all remaining binary splits. In particular the leftmost coefficient is odd at every depth, so permissible single-flip effects include
```
(1+z), (1+z)², …, (1+z)^d .
```
These are independent by distinct leading degree and span exactly the degree-at-most-d polynomials with coefficient sum zero over F₂. Every w has coefficient sum zero exactly because a constant top-row translation changes no difference. This proves the classification and the equal fiber sizes. Every strict sign array can actually occur over positive integers by choosing a positive apex and building upward with signed partial sums and sufficiently large translates. The parity of the top row may also be prescribed via those translates.

## From coefficients to necessary pins

For fixed signs and known parity at every top position, determining the apex modulo 2^h from individual top pins needs exactly those positions with v₂(w_i)<h−1 (zero coefficient has infinite valuation). At such a position, if a pin can read low bits rather than the whole number, the least required precision is modulo 2^(h−v₂(w_i)). The sufficiency is linear. For necessity in the worst case over rows in the sign cone, take a positive integer point with the prescribed parity and scale it by a sufficiently large odd integer, making every strict comparison margin large. An underprecise or absent pin admits a perturbation at that one coordinate by a multiple of two, preserving every other entry and the whole parity array but changing the apex residue. This is a worst-case measurement bound, not an assertion that every individually pinned concrete prefix has room for that perturbation.

- **Mod four:** exactly 2^popcount(d) positions need a pin, for every strict sign array. They are the positions picked out by the ordinary Pascal parity addresses.
- **Mod eight:** the exact number, across uniformly chosen strict sign arrays, is 2^popcount(d) + Binomial(n−2^popcount(d), 1/2). The odd-coefficient positions always count; among the even positions the bits distinguishing 0 from 2 modulo four are independent, since at least one odd position is available to satisfy the one sum relation. In particular there are signs for which **all n** top positions are needed.

For example d=4: mod four needs exactly the two endpoints. Mod eight can need all five positions. This shows why the sparse parity read and a genuinely higher-height read are different budgets. The [last-coordinate collar](https://github.com/eliottcassidy2000/math/commit/ea572a1fa954e2e4b054ada230c28089b432c8a7) gives an independent actual-prefix example where a named endpoint is indispensable; the present classification allows every interior position to be indispensable in an appropriate synthetic chamber.
