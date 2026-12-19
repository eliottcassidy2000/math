# Preserving the most Rule 126 columns can force longer individual moves

The [exact column-change count](https://github.com/eliottcassidy2000/math/blob/6d0e6933c43789f1360e89168bdadd4e88cad0b2/research/rule126-crossing-panel-exact-column-transport.md) and [exact total displacement](https://github.com/eliottcassidy2000/math/blob/5ac08e89c13cedb382a4a97e90f45bd7c0a245df/research/rule126-triple-bijection-exact-column-distance.md) can be attained together. The third objective, minimizing the longest individual displacement, is different. Already at width eight the minimum possible longest move is one column, but it becomes three columns if the number of changed columns is held at its optimum of six.

## Exact general readout

For any two equally sized multisets on a line, matching the sorted lists minimizes the maximum absolute displacement. To see this, take an inverted pair, with x≤x' matched to y'≥y. Each of the two non-inverted distances |x−y|, |x'−y'| is bounded by max(|x−y'|,|x'−y|). Thus uncrossing lowers no feasibility bound, and iteration gives the sorted match.

If the number of changed columns must be minimal, every column must use its full stationary capacity, the smaller of its two masses. The remaining source and target supports are now disjoint. Sorting these residual lists gives the exact optimum maximum distance subject to that stationary-count constraint. Compute either cost with a two-pointer pass over column histograms, consuming the smaller current multiplicity each time, without expanding the triples.

## The first separation and finite range

At width eight, crossing counts are (1,2,7,7,4,9,5,4) and panel counts (1,2,5,3,8,9,7,4). After saturating stationary capacity, supplies of 2 at column 2 and 4 at column 3 must meet demands of 4 at column 4 and 2 at column 6. At least two triples must arrive in column 6 from column 3 or earlier, forcing distance three; the residual order matches achieve it.

By allowing more moves, the net per-cut flows are 2,6,2,2 across cuts after columns 2,3,4,5 and zero elsewhere. These are achievable as separate unit moves using the displayed local masses. Exactly twelve triples move, and no distance-one matching can move fewer: every unit move crosses one cut and the net flows sum to twelve. Both solutions still attain the same minimum total distance of twelve. Thus the small example already separates the two natural tie-break rules for optimal total transport.

Direct masks and the sorted multiplicity pass give:

| Width | Unrestricted minimum longest move | Minimum longest move with maximal stationary count |
|---:|---:|---:|
| 4 | 1 | 1 |
| 8 | 1 | 3 |
| 16 | 3 | 5 |
| 32 | 5 | 11 |
| 64 | 9 | 22 |
| 128 | 18 | 43 |
| 256 | 36 | 86 |
| 512 | 72 | 172 |
| 1024 | 143 | 343 |

The table is an exact finite computation, not a limit formula. Its counts use the [marked column masks](https://github.com/eliottcassidy2000/math/blob/1575bb27f09a12ef69d70829c2394444d7c5ae67/research/weil-rule126-panel-bijections-must-move-columns.md). The scope is the public fixed-seed Rule 126 comparison only.
