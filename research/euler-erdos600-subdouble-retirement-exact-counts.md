# Closed enumeration of all subdouble ternary retirement boards

Use [Hadamard's classification](https://github.com/eliottcassidy2000/math/blob/bb4b16d8dfd103bfd3f4d0ee7176ee89175fb1f6/research/hadamard-erdos600-all-subdouble-ternary-retirement-layers.md), with d labeled axes and three labeled symbols per axis. A retirement has no coordinate line with exactly one occupied cell. For the subdouble size k_j=2^(d+1)-2^(d-j), let U and X count the union and XOR shapes. The exact labeled counts are:

- j=0: 3^d binary boxes.
- j=1: U=d·3^(d-1), and X=6·binom(d,2)·3^(d-2) when d≥2.
- 2≤j≤d: U=binom(d,j)·3^(d-j)·3·6^(j-1).
- 2≤j<d: X=binom(d,j+1)·3^(d-j-1)·3·6^j. Set X=0 at j=d.

Pick the active axes and then choose the omitted symbol on each inactive axis, accounting for the binomial and the power of three. Work on the remaining axes. Fix any one active coordinate as vertical; this is not an extra counted choice. It has three occupied slices. Applying the classification along that coordinate must give the same type, since union and XOR have different active counts. For j≥2 there is a unique large slice, whose vertical symbol has three choices, and the other two slices are minimum binary boxes. In each remaining active coordinate, their ordered distinct missing symbols have six choices, the order coming from the fixed labels of the two small slices. The two boxes therefore determine the third slice uniquely. There is no hidden division by a symmetry factor; the axes and symbols are named.

For j=1 the union core is just the whole one-axis line. The XOR core is a two-axis board whose every row and every column has exactly two cells: the missing cells are the graph of a permutation of the three symbols, giving six choices. This also explains why applying the unique-large-slice rule to j=1 would overcount.

For d=3 the totals are 27,81,270,108, agreeing with the exhaustive replay. The edge counts from the classification distinguish the two types whenever both exist, so these formulas also give the exact frequency of the higher-edge type at a fixed layer. This is an enumeration within the sparse ternary host, not a resolution of Erdős #600.
