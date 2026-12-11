# One anchor on a closed knight tour needs exactly 63 probes

**PROVED by finite exhaustion.** On an arbitrary binary $8×8$ board, the target consists of all row, column and two diagonal-family parities. The allowed measurements are exactly one absolute cell bit and any chosen edge XORs from one closed knight tour. Optimizing over the tour, the anchor and the retained edges gives a minimum of **63 total probes**. In particular there is no closed tour with two adjacent invisible intervals and a single remaining anchored interval. This closes the earlier 62–63 range. [Original range and upper witness](../chess_four_line_rank39_knight_probes_20261204/README.md) · [Earlier small-pair exclusion](../chess_39_dihedral_knight_integer_20261207/README.md)

## Why it suffices to search one ghost at a time

Call a set of cells a *ghost* when its indicator has even intersection with every target line. Along any connected path of retained knight-edge XORs, its cell bits can be recovered up to a common flip. The anchor fixes that flip on its own component. Every other component can be flipped independently. Therefore the measurement set recovers every target parity exactly when each unanchored component is a ghost.

If there were at most 62 probes, at most 61 of the 64 tour edges would be retained. Thus at least three edges would be omitted and the tour would be cut into at least three paths. Keep the anchored interval $C$, and join adjacent unanchored intervals until exactly two nonempty unanchored intervals $A,B$ remain. Their indicators are still ghosts by addition over the binary field. Around the tour the order is $A,B,C$. Consequently the union $U=A∪B$ is itself a ghost **and** contains a spanning knight path, namely the one obtained by joining the two adjacent intervals. The complementary cells $C$ also span a path. Searching for this union before examining its internal splits is what makes the exhaustion small.

There are $46$ target lines. Their binary measurement matrix has rank 39. The 25 translations of the mask with $8r+c$ labels $26,19,25,16,11,2,8,1$, through offsets $(i,j)$ for $0≤i,j≤4$, are independent ghosts. The replay establishes both ranks by binary elimination and tests every generator on each of the 46 lines, so they span the entire ghost space $K$.

## The complete finite exclusion

Enumerate all $2^{25}-1$ nonzero members $U$ of $K$ in Gray order, toggling a single generator per iteration. For both $U$ and $C=U^c$ require equal black/white counts, connectivity, no isolated vertex, and at most two vertices of degree one in the *induced* knight graph. If there are two such vertices they must have opposite colors. All conditions are necessary: a nonempty ghost has even cardinality by summing its row parities, the complementary interval likewise has even cardinality, and a spanning knight path of even order has opposite-colored endpoints. Retain the least mask among the eight genuine symmetries of the square. These operations preserve all line parities, knight edges and path existence.

For each surviving union, find the kernel of $K→\mathbf F_2^C$ by eliminating the generator values on forbidden cells, retaining the full masks in the row operations. This produces a basis for the ghosts *contained* in $U$. For each member $A$ of that subspace, $B=U\setminus A$ is automatically a ghost. Test each nonempty unordered split once and apply the same necessary path conditions to each part.

| Stage | Count |
|---|---:|
| Nonzero ghost unions before tests | 33,554,431 |
| Canonical unions passing both induced-path tests | 116 |
| Of these, unions whose supported ghost space has dimension at least two | 77 |
| Splits passing both further induced-path tests, after ordering the two masks | 5 |
| Splits compatible with the three cyclic joins | 0 |

No size cutoff for any interval enters this count. The five surviving splits are listed below in hexadecimal, with bit $8r+c$ representing cell $(r,c)$. A possible endpoint of a ghost is any vertex from which a depth-first search can visit every vertex in that ghost once. The replay computes the full endpoint sets by trying every start and each unused knight neighbor.

| $A$ | $B$ | Sizes | Obstruction |
|---|---|---:|---|
| `00000c1214050906` | `0000304828a09060` | 12, 12 | No knight edge between possible endpoints of $A,B$. |
| `0000006096996906` | `0669999660000000` | 16, 16 | A forced endpoint of $C$ reaches no possible endpoint of either ghost. |
| `0060909066090906` | `0609096690906000` | 16, 16 | Neither ghost has a spanning knight path. |
| `0000304828a09060` | `0609051414050906` | 12, 16 | No knight edge between possible endpoints of $A,B$. |
| `0000001842bd8166` | `6681bd4218000000` | 16, 16 | No knight edge between possible endpoints of $A,B$. |

In the second row, the possible endpoints are $2,14,25,37$ for $A$ and $29,33,54,58$ for $B$. The complement has leaves 7 and 63, so both must be ends of its interval. Square 7 can reach only 13 or 22, while square 63 can reach only 46 or 53. This also explains why a valid join between the two ghost paths alone cannot complete the tour.

## Attaining 63

Use the following closed tour in zero-based $8r+c$ order. The twelve-cell ghost follows on its own line.

```text
0 10 16 1 18 35 20 5 11 26 36 30 15 21 6 23 29 12 2 8 25 40 57 42
27 33 48 58 52 37 43 28 45 62 47 53 63 46 31 14 4 19 9 3 13 7 22 39
54 60 50 56 41 24 34 51 61 55 38 44 59 49 32 17

18 35 20 5 11 26 36 30 15 21 6 23
```

Omit the two edges $1$–$18$ and $23$–$29$. Take the absolute bit at cell 0 and all 62 remaining edge XORs. The displayed twelve-cell interval is a ghost, so its unknown common flip changes none of the target parities. The replay checks the unique occupancy of all 64 cells, all 64 knight steps including closure, the anchor position, and the entire ghost signature. This result concerns the full rank-39 parity observer; the six integer-valued Nim-histogram classes and the seven binary ones are smaller targets. [Nim histogram classification](GAMES.md)

From the repository root, compile and run the standalone replay:

```sh
c++ -O3 -std=c++20 05-knowledge/results/nim39_fraction_dynamics_20261210/check_knight.cpp -o /tmp/math-check-knight63
/tmp/math-check-knight63
```
