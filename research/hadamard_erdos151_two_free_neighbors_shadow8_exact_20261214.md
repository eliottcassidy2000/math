# Two free neighbors with an eight-site shadow

**Restricted theorem.** At maximum degree nine and order n>=40, a center of degree nine with exactly two free neighbors has a safe ten-set if their exterior shadow has size at most 8+n-40. Free means lying in no triangle; safe means containing no ambient maximal clique of size at least two. There is no condition on other marks, link shape, or deficits. The earlier [sponsor-cap result](https://github.com/eliottcassidy2000/math/commit/2415eed5d0c42f791b017326337573dccbc59ed7) had allowance seven.

Keep the two isolated link sites and precisely 22 outsiders that avoid both. In the active link of size seven each site has at most seven minus its link degree usable exterior contacts: retain its neighbors, remove the other active sites, and any larger set of outsiders sharing that site gives a common extender for every new clique. The aggregate exact-two ledger with these caps gives 22 rows, all with four link edges and three, four, or five simple mates. With seven nonisolated sites and four edges the link is a path on three vertices plus two disjoint edges. In particular it is triangle-free.

## Keep the actual mixed sets, not just their sizes

Use the [order-43 shared-partner and doubled-representative bills](https://github.com/eliottcassidy2000/math/commit/33f62ac8f18cb2bac51f69e31c59399a135b3660) and the [forced triangle debit](https://github.com/eliottcassidy2000/math/commit/3b62ab1508ec736d287f61ce943ecac240142723). Both apply with the isolates kept, since all inserted outsiders avoid them. Write H for the support graph on simple parents, J for the graph of actual free mate edges, and T_x for the simple partners of each nonsimple parent x. The necessary bill, across all mate degrees, is

    W(H) + 2e(J)
      + sum_x [binom(|T_x|,2) - e(J[T_x]) + 2e(H[T_x])]
      + sum_single xy |T_x intersection T_y|
      + sum_doubled xy (|T_x| + |T_y|)
      <= 8w.

Here w is the number of simple mates, W(H) counts its wedges, and the final two sums run over exact supports with two nonsimple parents. For such an xy, the intersection T_x intersection T_y must be independent in J. A mixed wedge whose two leaves form an edge of H has two *forced* crossed blockers, not zero: use the supported triangle separately from each leaf. Each blocker names a representative pair and an opposing mate, so no other wedge or nonsimple-representative bill can duplicate it. This is why the triangle debit must still be charged after applying the common-partner test.

The earlier numerical versions used only |T_x|. Here the exact replay enumerates the small triangle-free H and J charts with H contained in J, then the permitted T_x subsets. It reserves the actual H support incidences and one mate at every simple parent before testing the mixed incidences, and uses the repeat-matching rule on nonsimple pairs. For a given mixed-degree list this examines all legal placements against the individual parent caps and all possible mate graphs, even if some could not arise in a host. No placement passes for any of the three simple widths. This does not establish the next allowance of nine.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/30ea71ed7f8ecbd95f9323ae28544cfb7eeeaff8/research/hadamard_erdos151_two_free_neighbors_shadow8_exact_20261214.cjs).
