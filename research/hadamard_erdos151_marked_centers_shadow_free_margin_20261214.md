# A shadow-free four-plus-half-isolates bound for marked centers

**Restricted theorem in terms of order and maximum degree.** Let d>=6, let v be a vertex of maximum degree d, and let k be the number of isolated vertices in its link. If the order is at least

    floor(d²/2) + 4 + ceil(k/2),

then there is a safe (d+1)-set, with **no assumption on the size of the isolated-neighbor shadow**. In particular the bound with ceil(d/2) in place of ceil(k/2) applies to any maximum-degree-d host. This is an order/degree theorem in the Erdős #151 program, not a solution of [the room's original transversal problem](https://www.erdosproblems.com/latex/151).

This uses the [full two-contact support chart](https://github.com/eliottcassidy2000/math/commit/21ac6008c7335220c75159946f144d2636a5d1cb) on the *whole* link, including isolated parents, instead of keeping the isolated parents permanently as in the [shadow-sensitive test](https://github.com/eliottcassidy2000/math/commit/cef6cffb50a4f3ac7437cbb21baec951e6d92cb0).

Put S=N(v), u=|V-N[v]|, delta=(d-k) mod 2. The total exterior supply is at most D=d(d-2)+k-delta: there are at least ceil((d-k)/2) edges in the link. Set t=2u-D. Under failure, at least t outsiders are simple mates at distinct parents; write w for their number. Apart from them every outsider needs at least two contacts, so at least u+t-2w outsiders have exactly two. The hypothesis on the order gives t>=6, taking into account the parity of d-k.

Let k_S and k_N count the isolated sites among the simple and nonsimple parents respectively. Cross pairs with one parent of each kind cannot repeat, so the number c of mixed exact two-contact outsiders is at most w(d-w). If b counts the exact two-contact outsiders having both parents nonsimple, then

    c+2b <= (d-w)(d-2)+k_N.

Indeed a nonsimple parent consumes one link contact unless it is isolated. Subtract b+c from the total of exact two-contact outsiders. The number h of simple supports satisfies

    h >= [w²-6w+3t+k_S-delta]/2.

No support uses a free edge at v as a premise. The exchange is exactly the earlier one: retain S outside the selected few parents, replace those parents by the named outsiders, and regard v as the witness that the retained part alone has no ambient maximal clique. If a simple parent is isolated in the link this does not invalidate the swap or the two possible crossed blockers.

For t>=6 the last bound is at least w²/4+(w-6)²/4-1/2. With w>=6, this exceeds Mantel for w>=8 and forces complete bipartite equality by integer rounding for w=6,7. The latter has a K_(2,3), ruled out by the open-wedge argument. Contradiction.

The formula also records what can improve the margin: each *isolated site with a simple mate* returns one unit to the doubled support count. The shadow test and the shadow-free test spend different resources; whichever applies can be used without the other.
