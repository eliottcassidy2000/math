# Erdős #151: an unmarked degree-nine center suffices at order 44

**Restricted theorem.** A graph of maximum degree nine and at least 44 vertices has a safe ten-set if it has an unmarked degree-nine vertex. Free means in no triangle, unmarked means incident with no free edge, and safe means containing no ambient maximal clique of size at least two. All other vertices may be marked. This strengthens [the 45-vertex pruning result](https://github.com/eliottcassidy2000/math/commit/64101ababe5bcff9c380b40d7bd6694f070c522e); this proof needs neither the local no-touch theorem nor pruning.

Retain the center v, S=N(v), and 34 outsiders, so |S|=9. The center remains unmarked because every triangle witnessing a center edge lies in N[v]. Safety in this induced graph lifts to the original graph. Suppose no safe ten-set exists. There are w simple mates (one contact in S, necessarily free), at most one per parent. The supply of contacts is at most 62 because the center is unmarked and its link has at least five edges. Each outsider other than a simple mate needs at least two contacts. Thus 6<=w<=9, and at most w-6 outsiders have three or more contacts. It follows that at least 40-2w outsiders have exactly two contacts. Every link site has at most seven exterior contacts, already seeing v and a link neighbor.

## Use all exact two-contact sites, not only the double-free ones

Put a support between two simple parents whenever there is an outsider with exactly this pair as contacts. The support is unique: two representatives of the same pair, together with either simple mate, can replace the parents. The representatives cannot contribute a free edge to the exchange because they have a common parent, and the mate cannot be adjacent to either representative because its parent contact is free. This uniqueness works when just one of the two parents is simple, too.

A support ab forces the edge M_a--M_b to be free: remove a,b and add their two mates and the representative. The two mate–representative edges are absent, so this mate edge is the sole possible obstruction. Consequently the simple support graph is triangle-free.

The [six-cell wedge proof](https://github.com/eliottcassidy2000/math/commit/d2bbd1281966d90aa5500741943bee7bbd6497ce) survives without assuming that either of the representative contacts is free. For a wedge with supports ab,bc remove a,b,c and add both representatives and the mates at a,c. As before each mate misses the representative having its parent. The possible newcomer graph is now a subgraph of a four-cycle rather than necessarily of a path, so it is still triangle-free. The new edge between the representatives, if present, is not free because of the common parent b. The edge between the two mates cannot be free because they both see M_b. Thus one of the two crossed representative–mate edges is forced free. A full 2-by-3 simple support chart now gives the same exclusive-role contradiction as before. Therefore the simple support graph H contains no K_(2,3).

## Close the contact count

Write m=|E(H)|. The nonsimple parents can account for at most 7(9-w) exact two-contact outsiders. By uniqueness,

    m >= 40 - 2w - 7(9-w) = 5w - 23.

A triangle-free K_(2,3)-free graph on w vertices satisfies

    sum_i binom(d_i,2) <= 2[binom(w,2)-m],

because an adjacent pair has no common neighbors and a nonadjacent pair has at most two. By balancing the degrees at each fixed sum this rules out w=7,m>=12; w=8,m>=17; and w=9,m>=22. (The minimal left sides at the respective thresholds are 30,56,86; the right sides are 18,22,28.) At w=6 it implies m<=8. Equality m=8 would force the degrees 3,3,3,3,2,2 and exactly two common neighbors for every nonedge. A degree-two vertex and its three nonneighbors then all share its two neighbors, a forbidden K_(2,3). Thus m<=7.

For w=6, at least 28 outsiders have exactly two contacts, so m=7 would leave exactly 21 touching the three nonsimple parents. All 21 of their possible exterior slots would be spent on those outsiders. Each of these outsiders must therefore touch exactly one nonsimple parent, spending the other contact at a simple parent. But each nonsimple parent has only six possible simple partners, and repetition of a pair with a simple parent is impossible. This permits at most 18 such outsiders, a contradiction.

The small but useful transport is that a representative edge may be present without being free. Retaining this distinction enlarges the support chart without changing the two crossed blockers. The proof is restricted to an unmarked center and does not settle order 43 or unrestricted #151.
