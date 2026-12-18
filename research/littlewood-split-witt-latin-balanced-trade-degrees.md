# Which minimum Latin contact trades preserve balance?

On the fixed four-direction plane use the [minimum checkerboard trade theorem](https://github.com/eliottcassidy2000/math/blob/ffbcf061e6677e53e9647d519121afc4152a58b2/research/riemann-witt-latin-contact-register-minimum-fault-neighbors.md) and the [named load histogram](https://github.com/eliottcassidy2000/math/blob/f4afb58a77ba4d662bcb6585b399f42fd22d0194/research/split-witt-four-affine-directions-complete-contact-histogram.md). The first counts nearby legal boards and the second counts balanced boards. Their intersection is not the full neighborhood of a balanced board.

## Exact load test
In an arity-r box let the input differences be d_i in F_2^2 and the alternating output-symbol difference be delta != 0. Before the trade the physical direction at vertex v in F_2^r is
```
c + sum_i v_i (d_i + delta).
```
After the trade add delta. Put H=span_i(d_i+delta). Each direction in c+H occurs 2^r/|H| times, and each outside is absent. The trade preserves all four named directions iff delta belongs to H. Otherwise it transfers the entire uniform load on c+H to the disjoint coset c+delta+H. Thus in the four-direction plane the two nonneutral cases are a single direction transfer and a parallel pair transfer. Multiply local units by the number of physical addresses per table cell.

This gives the exact balanced minimum-neighbor rule in any such dimension: the minimum-distance theorem changes only one table, so the other parity blocks cannot compensate. The general maximum is still attained under balance for arity r>=2. Use F(x)=L x_1 + L^(-1) x_2 + sum_{i>2}x_i with L of order three, so L+I is invertible and the table is balanced. The two adjusted differences of every two-symbol box are the two distinct nonzero vectors other than delta. They span the plane, so every box is neutral. Dimension 16 has r=3 and attains 48.

## Dimension 16
All 55,296 labelled local tables give 147,456 directed neutral minimum trades, 12,288 single-direction transfers, and 172,032 pair transfers. A full board is an ordered pair of tables; group by the first table's named load h and neutral degree i, then multiply with the counts for load (32,32,32,32)-h and degree j. A full board of that paired type has balanced minimum degree i+j at physical distance 128:

| Degree | Balanced boards |
|---:|---:|
| 0 | 140,693,272 |
| 8 | 331,852,032 |
| 16 | 316,412,928 |
| 24 | 7,799,040 |
| 32 | 5,121,792 |
| 40 | 41,472 |
| 48 | 20,736 |

This gives 4,035,575,808 undirected balanced edges at distance 128. Degree zero means only that a balanced move cannot have minimum physical distance; it need not be locked in the unrestricted graph.

Replay: use the exact same Latin enumeration as the linked histogram. At each leaf visit the 6^3 two-boxes in fixed coordinate order; discard unless one symbol occupies the four even corners and a second symbol the four odd corners. For each surviving box compute the XOR gauge at each corner, decrement its current direction and increment its direction XOR delta. Count zero differences by named h; the histogram convolution above gives the table.
