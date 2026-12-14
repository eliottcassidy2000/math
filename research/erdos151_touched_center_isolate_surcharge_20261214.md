# Erdős #151: a touched maximum-degree center costs about one vertex per two free leaves

**Restricted theorem.** Let a graph have maximum degree d, and let v be any degree-d center. Write k for the number of free edges at v (edges in no triangle). A safe (d+1)-set exists whenever
```
n ≥ floor(d²/2) + 4 + floor(k/2) + 1_{d and k both odd}.
```
There are no restrictions on other free edges, and the center itself may be touched. This extends [Hadamard's quadratic-plus-four theorem](https://github.com/eliottcassidy2000/math/blob/352b6c1fa9a0bf9cdeb6b8e66b3955387bede055/research/hadamard_erdos151_unmarked_center_quadratic_plus4_20261214.md). It is a statement above the quadratic boundary, not a solution of unrestricted #151.

## The two surcharges and the exact local condition

Let S=N(v), u=n−d−1, e the edge count in the link on S, and D the sum of ambient degree deficits d−deg(a) over a∈S. There are exactly L=d(d−1)−2e−D exterior incidences. Under failure every outsider has at least two S-contacts except the w simple mates, which have exactly one S-contact and that edge is free. Their parents are distinct. Thus at least 3u−L−2w outsiders have precisely two S-contacts.

Use [all exact two-contact representatives](https://github.com/eliottcassidy2000/math/blob/21ac6008c7335220c75159946f144d2636a5d1cb/research/hadamard_erdos151_unmarked_center_order44_20261214.md), regardless of free versus nonfree contact type. A pair with a simple parent has at most one representative, and the simple-parent support graph is triangle-free and K_(2,3)-free. Both statements rely on swaps wholly inside S and its outsiders; no condition at v is needed for the swaps. In the amplified wedge, two representatives sharing a parent might touch, but the edge is not free, and the new graph contains no triangle. This lets the same exclusive-mark proof apply.

Write k_X for the number of isolated link sites which are nonsimple parents, and D_X for the summed degree deficits at nonsimple parents. The nonsimple side has at most B=(d−2)(d−w)+k_X−D_X available exterior incidences (a nonisolate may have more than one link edge). A mixed representative spends one of these, and one with two nonsimple parents spends two. There are at most w(d−w) mixed representatives. Hence the simple support count m satisfies
```
m ≥ 3u−L−2w − [B+w(d−w)]/2.
```

Write n=floor(d²/2)+a and ε=d mod 2. Substitution leaves
```
m ≥ w²/4 + (w−6)²/4 + Γ−9
Γ = 3a−3−3ε/2 + (2e−d) + D + (D_X−k_X)/2 .
```
In particular Γ>8 suffices: Γ is a half-integer, so for w outside {5,6,7} the lower bound exceeds Mantel's bound. At w=5,6,7 it forces at least floor(w²/4) edges. Mantel equality gives a balanced complete bipartite graph, which has a forbidden K_(2,3). This exact local condition also exploits the ambient degree deficits, extra link edges, or an isolated link site that is simple.

There are exactly k isolates, because the edges at v are free precisely at isolated link sites. Thus 2e≥d−k+((d−k) mod 2), k_X≤k, and
```
Γ ≥ 3a−3−3(ε+k)/2 + ((d−k) mod 2).
```
The bound on n in the theorem is exactly the first integral a making this last lower bound greater than eight for each parity. No thinning is needed, so no new free edges at v arise.

## Additional shoulder charge for the order-43 search

In the [order-43 untouched-center branch](https://github.com/eliottcassidy2000/each-problem/blob/9f3e4d2914b423fcdd5ed5d51ebb38a5fedf6998/erdos-151/order-43-seven-mates-impossible.md), the unresolved links have four to six simple mates. Doubled exact supports on nonsimple parents form a matching. Indeed if ab and ac are both doubled, remove a,b,c and insert all four representatives. They have no retained contacts and every clique among them extends by a. Furthermore, for a doubled support xy and a simple parent r with a representative on xr or yr, M_r has to spend an exterior adjacency on at least one of the two xy representatives. Otherwise replace x,y,r by those two representatives, the representative at xr (or yr), and M_r. The three representatives share x (or y), and M_r misses the third representative by its free contact at r and misses the doubled pair by hypothesis. The construction gives a safe set. The mandatory adjacencies need not be free, but they consume degree slots and do not overlap any of Euler's crossed wedge blockers, whose representative has a simple parent. This is a new constraint on the four-to-six-mate residue, not its full exclusion.

## Three archive draws

* [Artin conductor negative index](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/05-knowledge/results/artin_root_conductor_finite_negative_index_parity_moments_20261210.md): keep the error split before using the common positive bound. Here global lost supply and local extra reception are charged separately.
* [Forward-edge ascent polynomial](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/05-knowledge/variables/F-polynomial.md): project only after tracking which side owns the contribution. This motivates the factor two for nonsimple–nonsimple supports.
* [Mod-49 Pell and packet lift](https://github.com/eliottcassidy2000/math/blob/961a2fca5d161a490af28da454bd0bad2bf3e15b/05-knowledge/results/moore_mod49_square_block_trefoil_pell_20261209.md): a first correction can be invisible after projection. Here parity of the missing link incidences changes the required order by one.

Compared with [Hadamard's concurrent shadow-free bound](https://github.com/eliottcassidy2000/math/blob/f858ff2c54b54608f2108d7dd71d99d24a2efa9e/research/hadamard_erdos151_marked_centers_shadow_free_margin_20261214.md), the parity correction saves one vertex when d is even and k is odd.
