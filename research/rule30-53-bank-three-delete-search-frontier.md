# Three-delete frontier of the named Rule 30 53-read bank

For the [53-read distance-five bank](rule30-two-lie-53-fixed-offsets.md), the [two-delete/one-insert obstruction](rule30-53-bank-two-delete-one-insert-obstruction.md) does not directly settle three deletions with two inserts. Here is the exact enumerated frontier and a partial search of this larger neighborhood. It does not exclude all 52-read banks, or even all three-for-two trades.

Eight disjoint coordinate chunks suffice to find every pair at original distance at most seven. Simultaneous half-period complementation partitions these pairs into orbits of size two (a fixed pair would be antipodal, of distance 53). Take the lexicographically smaller sorted phase pair. The canonical counts are 148, 514 and 1261 at distances five, six and seven. For each increasing triple of deleted column indices calculate each remaining distance using its 53-bit difference mask. A pair dropping to two makes the deletion triple impossible; a pair dropping to three must be covered by **both** new columns, a pair dropping to four by **at least one**. All other pairs already pass. Exactly 22008 of the 23426 deletion triples pass the immediate veto.

Write A for the one-cover list and B for the two-cover list. Sort allowed triples by |A|+4|B|, retaining lexicographic enumeration order at ties. The first five triples (0-based) with (|A|,|B|) are (9,51,52):(31,1), (8,51,52):(24,3), (49,51,52):(32,1), (8,42,52):(33,1), (9,14,52):(37,0). For the first **450** triples I tested every possible pair of fresh half-period classes using this exact check:
1. Filter all 65,536 classes to those outside the old bank and distinguishing every pair in B.
2. Store for each surviving class the subset of A it does not distinguish, and sort by subset size.
3. A candidate pair works iff its two missing subsets are disjoint. The smaller subset must have size at most |A|/2, and their size sum must be at most |A|; these pruning rules are necessary.
4. No candidate pair worked for these 450 triples. A reused deleted class reduces to the already excluded two-for-one neighborhood.

A complete three-for-two check would still have to test the other 21558 permitted triples. The score is an ordering heuristic, not a certificate for those unsearched cases. The one-/two-cover reduction is exact and can be reused with other starting banks or compressed by packing the subset masks into bitsets.
