# A capacity-two exterior union law with shared omitted rows

This extends the [one-copy omitted-cross union law](https://github.com/eliottcassidy2000/math/blob/8d6d8edeccf3879dcd7a3e6adaf1858ff8d6ed12/research/erdos600-omitted-crosses-arbitrary-link-union-law.md) to the capacity-two **relaxed exterior allocation**. An n×m board carries links whose supports are full rectangles obtained by omitting one row and one column. The omitted rows are distinct across links; omitted columns may repeat. Link i asks for q_i distinct cells. A cell may be supplied to at most two links. There is no further per-link row or column constraint in this lemma.

The existence test below is exact for this relaxation and uses the same marked omitted column before adding the two-copy charges. It does not fill the original triangle links or prove Erdős #600.

## Exact capacity of a subset of links

For a subset J of k links let s_c be the number omitting column c. Put l_c=k−s_c. Exactly l_c of the n cells in column c lie on the omitted rows of those active links. Those cells are covered by l_c−1 links and the other cells by l_c. Thus the effective capacity of the column is
```
l = 0      0
l = 1      n−1
l = 2      2n−2
l ≥ 3      2n.
```
Sum the column capacities to obtain K(J). In particular at k≥5 any capacity loss from 2nm is due to exactly one omitted column, which must contain all but at most two of J. This differs from one-copy coverage: a column with two active links loses **two** unit slots, even though it is covered everywhere.

Build the integer flow network with source-to-link capacity q_i, link-to-its-eligible-cell capacity 1, and cell-to-sink capacity 2. For a fixed choice of source-side links J, minimize independently over the side of each cell; the cost at a cell is min(2, number of eligible links from J). Therefore the exact criterion is Σ_{i∈J}q_i≤K(J) for all J. This is precisely the shared-witness check; summing the separate link footprints counts the same cell twice even when a third link makes that invalid.

## Compress all Hall inequalities

First require Σ_i q_i≤2nm. For each omitted column c and e=0,1,2, take **all** links omitting c together with the e largest quotas outside c, if they exist and the resulting subset has size at least five. Check that subset. These tests cover all subsets of size at least five: if there is no critical omitted column then capacity is 2nm; otherwise all but e links omit a single column, and the displayed capacity is unchanged when adding the other links from that column. Enlarging the subset only increases the total quota. Distinct omitted rows are essential for the l_c calculation.

For k≤4 it suffices to check one maximizing quota sum for each partition of k into omitted-column counts. To obtain it, for each column c sort its quotas and record its first four partial sums. Allocate the parts of the partition to distinct columns to maximize the sum of those prefix sums. This is a tiny labeled-column assignment (one may simply enumerate, or scan columns with a bitmask DP on the at most four parts). The capacity depends only on the partition; the following table lists the deficits from 2nm for the nonempty partitions.

| k | Omitted-column partition | Deficit |
|---|---|---:|
| 1 | 1 | 2nm−(n−1)(m−1) |
| 2 | 2 | 2m+2n−2 |
| 2 | 1+1 | 2m+2n−2 |
| 3 | 3 | 2n |
| 3 | 2+1 | n+3 |
| 3 | 1+1+1 | 6 |
| 4 | 4 | 2n |
| 4 | 3+1 | n+1 |
| 4 | 2+2 | 4 |
| 4 | 2+1+1 | 2 |
| 4 | 1+1+1+1 | 0 |

The two k=2 partitions happen to have the same capacity even though their one-copy footprint unions differ. This is an example where using union size alone, rather than its exact one-copy and two-copy occupancy, changes the answer.

This combines the [crown's selected-pair sharing](https://github.com/eliottcassidy2000/math/blob/795abde0a0ae60e9114e7223f7b8211a3b03eb7d/research/gilbreath-crown-punctured-mixed-five-set-cap-81.md) with the [one-register Collatz veto](https://github.com/eliottcassidy2000/math/blob/d1a762132f1696a922355a1e8f7db061e2de3fd1/research/collatz-length67-common-exponent-veto-at-5-and-97.md): the resource cap is evaluated on one jointly chosen state. The [private-hole atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/77c46a3d641e0acd26827393e66552bf9d7cf24c/abstract-concepts/cyclic-wheel-span-and-private-holes.md) similarly distinguishes a named occupancy threshold from a total count.
