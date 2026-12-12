# The alphabetic proposal-then-verify template really needs 92 probes

[Littlewood's 92-probe decoder](https://github.com/eliottcassidy2000/math/blob/8bb4cfadaee2ffde0d30c94953c32d70f060a085/05-knowledge/results/littlewood_crt_phase_two_lie_92_upper_alphabetic_tree_20261212.md) is sharp **within its architecture**, even if the final search may ask arbitrary binary questions. A 91-probe improvement must change the pass, not merely build a better alphabetic tree.

The architecture first reads all 78 bits once. It then searches for the first differing index using comparisons of that index to thresholds (and a sentinel for none), reaches a proposed index i, and makes a separate singleton test of that proposed bit. It may then perform arbitrary adaptive binary queries. Assume i is numbered 0,…,77 in the search order. Follow the branch where the first pass has one lie, at i, and the proposal comparisons and verification are all honest. The hidden word flipped at i has one lie still available. Additionally every word flipped at i and at one later index is consistent with exactly the same entire transcript, with no lies left. Thus the final state contains a center with one lie and at least 77−i clean neighbors. With t final binary reads its necessary volume is
```
                         1+t+(77−i) ≤ 2^t.
```
If i≤19 this needs at least seven reads (six has room for only 57 neighbors). If 20≤i≤50 it needs at least six reads (five has room for only 26 neighbors).

A total budget 91 leaves 13 probes after the scan, one of which is the separate verification. Therefore the 20 proposal leaves with i≤19 must be at depth at most five, and the next 31 at depth at most six. These are distinct leaves of the truthful threshold decision tree: its transcripts depend only on the first differing index. But their Kraft sum alone is
```
                         20/32 + 31/64 = 71/64 > 1.
```
No such proposal tree exists, whether alphabetic or not. The argument permits extra early stopping only if a leaf really finishes after identifying the hidden word; on the displayed branches at least the stated set remains, so early stopping cannot remove the volume requirement. The exact unrestricted physical answer remains between 91 and 92. A method that merges verification into another informative comparison, or interleaves initial digit reads with the proposal search, is not excluded.
