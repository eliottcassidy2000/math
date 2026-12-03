# Extending the five-tetrahedral and seven-octahedral lower ranges

**FINITE-EXACT.** Write \(T(i)=i(i+1)(i+2)/6\), \(O(i)=i(2i^2+1)/3\) and allow index zero for padding. The repository's previous four-term coverage ends at \(10^{12}\) for octahedra and \(256\cdot10^9\) for tetrahedra. The checks here extend the two ranges to \(1.2\cdot10^{12}\) and \(280\cdot10^9\), respectively. Both additional intervals have no four-term holes. [Inherited octahedral seed and small exceptions](../pollock_trillion_seed_small_form_20261203/README.md) · [Inherited tetrahedral seed and small exceptions](../pollock_dual_solids_eight_bridge_20261203/README.md)

The checker marks all sums of three ordered-by-size rows in each tile and a left overlap. For fixed first and second rows, the eligible third indices form an interval, whose endpoints move toward smaller indices as the second row increases, subject to the required index order. Shift the resulting bitset by the fourth row, including shift zero. Testing only a finite prefix of fourth rows suffices when every output bit is set. Where a bit stays zero the restricted test alone does not establish a four-term hole. The octahedral run used fourth indices 0 to 256, the tetrahedral run 0 to 128. Both printed zero uncovered.

For the lift, let every integer from \(C+1\) through \(L\) already have a \(j\)-term representation. Adding a row of size \(A(i)\) covers \([A(i)+C+1,A(i)+L]\) in \(j+1\) slots. These translates have no gaps while \(A(i)-A(i-1)\le L-C\). Both sequences have increasing gaps. Let \(h\) be the last index satisfying that inequality. We obtain coverage through \(A(h)+L\), apart from previously determined small exceptions. The small budget counts and their classifications are inherited from the exhaustive seed below \(C+1\); the lift only adds coverage above it. [Exact endpoint calculation](lifts.py)

| Shape | Maximum positive rows | Input four-, five-, or six-term exception ceiling \(C\) | New inclusive endpoint | Exceptions through endpoint |
| --- | ---: | ---: | ---: | ---: |
| Octahedral | 5 | 65,285,683 | 309,815,065,268,908,176 | 180 |
| Octahedral | 6 | 11,579 | 40,645,975,469,211,268,222,979,695 | 12 |
| Octahedral | 7 | 309 | 61,078,740,584,301,471,607,393,545,586,439,071,551 | 0 |
| Tetrahedral | 5 | 343,867 | 69,844,417,560,400,060 | 0 |

Through the five-octahedral endpoint, 168 heights require exactly six terms and 12 require exactly seven. The first height requiring eight, if it exists, lies above the displayed endpoint and below the analytic tail. Each theorem quantifies over heights, allowing the entire input diagram to change. A row-preserving repair has additional constraints. [Universal tail](UPPER.md) · [Marked-row repairs](REPAIR.md)

Reproduce from this directory. Block boundaries may be partitioned across independent runs.

```sh
clang++ -std=c++17 -O3 -pthread window_cover.cpp -o /tmp/pollock-middle-window
python3 -B window_check.py /tmp/pollock-middle-window
/tmp/pollock-middle-window octa 1000000000000 1200000000000 256 250000000 4
/tmp/pollock-middle-window tetra 256000000000 280000000000 128 250000000 2
python3 -B lifts.py
```
