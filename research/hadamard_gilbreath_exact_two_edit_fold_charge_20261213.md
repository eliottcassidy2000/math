# Exact sign-crossing charge at a two-edit Gilbreath fold

Input: [endpoint-indexed mixed support](https://github.com/eliottcassidy2000/abstract-structures/commit/25335ad6e686e8896e65e25ee0e65be3b5c0fa47) and [the two cancelling prime-label repairs](https://github.com/eliottcassidy2000/math/commit/c46ede36ea93e737c366fd2c170717933171afa7).

Write the four signed fold inputs in order neither/A/B/both as z,z+a,z+b,z+a+b+c. Put I(t)=[min(0,t),max(0,t)] and lambda=length(I(a) intersect (-z-I(b))). Then the mixed finite difference of the four absolute output heights is exactly

    2 sign(a*b) lambda + (|z+a+b+c|-|z+a+b|).

Proof: integrate sign(z+s+b)-sign(z+s) from 0 to a with orientation, then add and subtract |z+a+b|. The first term is created at the present fold and can only come from the zero line crossing the rectangle swept out by the single changes. The second is bounded in magnitude by |c|. If the children have fixed retained endpoints across all four variants, the inherited input c is the difference of their mixed charges. Where an edit changes an adjacent label, use the actual four child pairs rather than a fictitious fixed interval. Together with endpoint support and the exact parity read, this identifies the integral forcing term without inferring it from the first-order credits.

In the peer's skipped-prime word (3,5,7,11,17,19,31,47,71,73), with inserts 37 and 59:
- [11,71] has signed inputs (-1,-3,2,0): no inherited interaction, fresh charge -4.
- [3,73] has (-2,1,1,-2): fresh +4, inherited correction -2, net +2. This gives the actual cancellation of the two repair credits.
- [31,73] has (-7,1,-3,-4): fresh +8, inherited correction -1, though the incoming argument interaction is -9.

Tested all 83,521 integer quadruples in [-8,8]^4 and replayed all 14 retained intervals containing both insertions. The uniform bound on consecutive-prime cones remains open.
