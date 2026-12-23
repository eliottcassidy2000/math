# Sharp nearest-neighbor XOR tariff for the Rule-90 complete bank

Combine the [Rule-90 realization](https://github.com/eliottcassidy2000/math/commit/1554a16ed089f799dc174a940dab1288d7c7d10b) and [unrestricted pair-query tariff](https://github.com/eliottcassidy2000/math/commit/07e0f624c04abd0c51c16d971c55a2b7fc5e1c68). On W=2^d−1 two-gap components (d>=2), the signature at component i is W XOR i, for 0<=i<W. Suppose a query may take the XOR of physically consecutive component roots only. The exact query cost is

    W−1−floor(W/4) = 3·2^(d−2)−1.

With a path of allowed query edges, its connected components are intervals. To recover all target linear forms each component must have signature XOR zero, and this condition suffices by taking its internal path edges. Thus one can omit an edge precisely at any internal zero prefix (the total XOR is zero and every valid partition has zero cumulative XOR at each break). All such breaks can be omitted simultaneously.

For k=0,...,W the XOR of the first k signatures is [W if k is odd, 0 otherwise] XOR the XOR of 0,...,k−1. The latter is 0, k−1, 1, k according to k mod 4=0,1,2,3. Consequently the internal zero prefixes are exactly k=4,8,...,W−3; the full prefix at W is also zero. This gives the exact grouping into successive four-component blocks followed by one terminal triple. The all-zero transcript argument from the unrestricted tariff applies unchanged, so adaptivity does not improve the worst-case query cost. The restriction is consecutive component roots, not consecutive physical raw sites (roots are two raw sites apart).

At d=3 the cost is still 5. At d=4 it is 11 rather than the unrestricted 10; at d=5 it is 23 rather than 21. Both formulas apply to the same coarse actual-prime-window setup, without claiming feasible alternative tapes arise from other prime windows or proving nonlinear coldness.

Archive joins: [the live erasure skyline](https://github.com/eliottcassidy2000/math/commit/8935366f00acd9a0f12076857300215792e8d5ba) makes physical adjacency part of the constraint, [the marked partner clock](https://github.com/eliottcassidy2000/math/commit/47d5a08f82cc8895004712dea84c3dd0917ca671) distinguishes placement from unlabeled count, and [the signed spectrum prefix index](https://github.com/eliottcassidy2000/math/commit/586f7c3af9f9f424e9d821037cbd104605f7032c) likewise locates every legal cut without enumerating the witnesses.
