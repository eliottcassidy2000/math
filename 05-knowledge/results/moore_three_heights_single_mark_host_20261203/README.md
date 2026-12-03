# Three heights, one host on the Moore side, and one context on the ordinary side

The integers 377001, 376973, 376917 are distinct ordinary tournament path counts and also successive marked Moore star-defect targets. Their two uses are not equivalent. This note gives a sharper common realization in each interpretation. Neither conjecture is resolved.

## Inheritance

The [marked Moore extremum](../moore_chanpak_inverse_20261129/NEIGHBORHOODS.md) is 1+2n+4e at n=3250 and e=92625, assuming no disjoint triple or disjointness square in the catalogue of marked odd cycles. Thus the three targets correspond to edge deficits m=0,7,21. The [earlier star completion and linear host obstruction](../moore_chanpak_star_deficiency_20261203/README.md) proves that concentrating the entire deficit at one marked center is an exact Moore-existence test. It also forbids defects 7 and 21 in a uniform 57-site, at-most-one-intersection representation on 3250 host sites, and gives a conditional 3252-site witness. The [reciprocal strip work](../moore57_marked_strip_trade_barrier_20261129/README.md) supplies a very large universal fixed host for arbitrary matching trades; the construction below concerns only one star but uses no extra sites.

In the ordinary spectrum the inherited ten-site witness for 13963 gives 377001 when joined to three directed triangles. The [Petersen-contact analysis](../moore_mazur_contacts_20261129/PETERSEN.md) already gives minimum twelve-site ordinary one-flip witnesses 376999↔377001 and 377001↔377003, in two different contexts. Those are not the three star-defect heights here.

## The full 57-branch Boolean family in a single host (conditional)

Let G be an odd-degree Moore graph of degree d≥7 and let u be any vertex. Use its own n=d²+1 vertices as sites. Start from neighborhood supports N(v). Each residual site x has a unique branch label in N(u): the unique common neighbor of u and x. The d residual branches each have q=d−1 sites. Every residual vertex has one neighbor in every other residual branch. These facts are the standard rooted radius-two decomposition and follow directly from unique routes.

Choose two representative sites from each branch. They can be chosen so that no neighborhood N(v), v≠u, lies within the union of the representatives and N(u). A branch hub's neighborhood contains u, outside the union. For a residual vertex v in branch i, the only other sites in its neighborhood are one prescribed site in each other branch. Independent uniformly random two-element choices hit all of those with probability (2/q)^q. The union bound over dq residual vertices is strictly below one for q≥6 and d=q+1: it is 42/729 at q=6 and decreases, for example by bounding (2/q)^q by (1/3)^q and noting that (q+1)q/3^q decreases. A deterministic choice also follows by conditional expectation.

Fix a cyclic order of N(u) and one gap, and insert all representatives into that gap in one master order, with the pairs grouped by branch. For any set L of branches, make a central directed cycle that keeps all old sites and inserts the first representative of each branch in L. If |L| is odd, insert also the second representative of any one branch in L. Use the master cyclic order throughout. All these central cycles prescribe compatible arrows: outside the gap they are identical, and all subpaths across the gap travel in the same direction. No arcs of the host need to change.

For each v≠u, cut the master order at some original site of N(u) not in N(v) (there is one, since any two neighborhoods share at most one site). Order the sites in N(v) that lie on the master by that order, then append the sites of N(v) outside the master, of which there is at least one. Orient this as a cycle. Any arc already prescribed by a central cycle within that support goes forward from the cut; the closing edge has a site outside the master. Other fixed cycles share at most one site, so they never conflict with each other. Fill all remaining tournament arcs arbitrarily.

The only new intersections at any level are exactly the chosen pairs between the center mark and its deleted disjoint neighbors. A residual representative is in only one branch-hub neighborhood. Hence all 2^d star-deletion graphs occur as disjointness graphs of n marks in a **single fixed tournament on n sites**, using exactly the same n−1 other marks throughout. Its value function on branch sets is the modular set function
    Z(L)=1+2n(d+1)−4|L|.
In particular the second mixed difference for distinct branch deletions is identically zero in this marked model.

## Sharp cost of changing only the central support

Keep all other supports exactly N(v), and suppose the selected missing edges at the center are a proper nonempty star L, m=|L|. To hit each of those m leaf neighborhoods a new site is necessary; none of N(u) belongs to one of them. A site can serve at most one of those constraints: the only common site of two branch-hub neighborhoods is u, and u would hit some undeleted edge as well because L is proper. Thus at least m sites are inserted, and since the supports are odd the symmetric difference must be even. The construction attains the lower bound m+(m mod 2).

If m is odd and m<d−1, every minimum edit must insert m+1 and remove none. The only other way of attaining distance m+1 is inserting m sites and removing one hub from N(u). But then the d−1 sites in that omitted hub's branch lose their sole old intersection with the central support. Each new site can restore at most one of these contacts, since it has at most one neighbor in the branch. This is impossible with m<d−1.

For nested stars L7⊂L21 choose the same second representative in a branch in L7. The three central widths are therefore **57,65,79**; the consecutive symmetric-difference costs are **8 and 14**, both sharp. For the second lower bound, each newly selected leaf forces one previously absent site and a site cannot serve two. The all-branch construction gives minimum cost from the top for every proper branch choice. It does not claim a minimum over encodings with more than one changed mark.

The price is loss of linear intersections. If r=m+(m mod 2) new sites are inserted and no sites removed, the total excess intersection multiplicity is exactly dr−m: each added site belongs to d fixed supports, and only m previously disjoint pairs become intersecting. Thus the three levels have excesses 0,449,1233. This pinpoints what the previous linear obstruction was buying. It is not a contradiction with the same-size host here, which is deliberately nonlinear away from the top.

Replay checks one-host Petersen replacements for every oriented edge, and all variants (including every legal choice of padding branch) at each of the 50 centers of Hoffman–Singleton, 14,400 marked catalogue versions. There is no degree-57 input to replay.

## Exact ordinary comparisons

Use the earlier [tagged core and two flanks](../chanpak_gap_star_ports_20261122/README.md): before and after a core D put transitive flanks in an ordered join, with words binary(x) and reversed bitwise complement of binary(y); an apex beats precisely the tagged vertices. On the left, bit 1 means the apex beats that site; on the right the same convention holds after complementing. The following exact results are certified with the literal outgoing masks in ordinary.js, independently of the flank formula.

One common pair of flanks (x,y)=(1,242) holds all three endpoints in a common 17-vertex layout. Using physical zero-based labels, the first transition reverses the pairs {2,5},{2,7},{3,5},{6,16}; the second {1,3},{3,16},{4,16}. In each transition all orders of just those specified flips have some count outside the endpoint interval. The smallest maximum excursions are 32802 and 50982 respectively. The replay tests every corner and all orders of the prescribed flips. These are not global flip-distance or monotonicity obstructions.

Two separate 20-vertex contexts do better in number of moves into 377001. Their four corner counts (unflipped, first only, second only, both) are

    (376917,280955,593861,377001)
    (376973,448605,378549,377001).

Thus each lower height has a literal two-arc route to 377001. The elementary mixed finite differences are −120898 and −73180. In the second square the best ordering only goes 1548 above the upper target. These large signed cancellations are absent from the modular marked set function. The exact arithmetic 28+56=84 is realized there by restored disjoint pairs, but here it is an ordinary path count only after accounting for all paths that use the switched arcs.

The three heights lie in one mod-28 class, all 9 (hence all 2 mod 7). Thus a plain ×7 construction from the previous session does not by itself produce them. Also adjacent target pairs are coprime; the two extreme values have gcd 3. A common unchanged ordered-join block with Hamiltonian count >1 cannot persist over either adjacent transition if all edits are outside it. This is a useful check on the inherited 27·13963 construction: it cannot simply keep its three triangle factors and move to either lower target.

Replays: node moore.js and node ordinary.js. None of the ordinary witnesses supplies the 3,250 marks satisfying the Moore hypotheses.
