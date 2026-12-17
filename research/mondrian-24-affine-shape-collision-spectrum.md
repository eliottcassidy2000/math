# The 24-tile Mondrian witness: all affine collisions, not just the first repair

Source: [Slaughter's exact coordinate CSV](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv), blob e9386d851af74b5c11b45cdc098ccc87fd8a9491. The public witness adapts a pattern from [platers/mondrian-problem](https://github.com/platers/mondrian-problem/tree/9d2c7c69972b861fa1f1e8fc67d01ccae348d052). The [minimum-piece dossier](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/tree/main/minimality) reports computer-assisted exclusion through 23 in the larger distinct-width class after rational normalization. That exclusion is not the Lean construction theorem and was not independently rerun here.

## Exact affine audit

All 24 dimensions are positive, equal-area (8,870,400), nonsquare and pairwise distinct up to rotation. The 276 pairs have disjoint interiors; the 156 endpoint-grid cells each have one covering tile. This is a 16,128 × 13,200 **rectangle**, not a 24-piece square.

The primitive integral coordinates use 16,128 × 6,600, with tile area A=4,435,200=2^8·3^2·5^2·7·11. The coordinate gcds of the published CSV are (1,2), including both lower and upper endpoints. On the primitive layout both gcds are 1, so every positive diagonal scaling with integer coordinates has positive integer factors (s,t).

Let w_i be each primitive width (already distinct) and let r=s/t. All ordered shapes stay distinct because their widths remain distinct. An unordered pair i≤j collides under a rotation (i=j means the tile becomes a square) **iff**
  
    r = A/(w_i w_j).

Indeed both resulting dimensions agree after swapping exactly when s w_i = t A/w_j. Hence the forbidden ratios form the reflection-center set of the marked log-width register: with x_i=log(w_i/√A), a collision occurs at x_i+x_j=−log r. This is a multiplicative sumset on divisors, not a geometric symmetry of the tiled canvas.

Of 300 unordered index pairs including the diagonal, there are **262** forbidden reduced ratios. The multiplicities of ratios are: 228 single, 30 double and four triple. The typed counts (rotated pairs + square tiles) are:

| Rotated pairs | Square tiles | Distinct ratios |
|---:|---:|---:|
| 0 | 1 | 22 |
| 1 | 0 | 206 |
| 2 | 0 | 28 |
| 3 | 0 | 4 |
| 1 | 1 | 2 |

Triple walls: 4/7 has (8,13),(10,22),(18,21); 12/35 has (9,17),(11,21),(12,16); 3/7 has (10,16),(11,20),(12,23); 11/28 has (13,19),(16,17),(21,22). No ratio produces four collisions. Ratio 1 hits (1,11),(2,18), ratio 2 hits (4,14), and ratio 1/2 is clean. Thus (s,t)=(1,2) is the unique optimal positive integral scaling in this oriented pattern, measured by the scale product. More generally every coprime positive pair (s,t) produces a candidate primitive affine realization, and this finite list decides it exactly.

The ratio that makes the primitive canvas square is 275/672, and is clean. Its least integer realization within this diagonal-affine family is the upstream 4,435,200-square. The rectangle and square have the same 24-piece layout, but different integer scales. None of the seven nonidentity normalized square symmetries maps **even one** tile to another tile of this certificate (compute after normalizing the container axes separately to [0,1]). As an affine self-bijection must permute the four vertices, the layout has trivial affine stabilizer. In particular the tile count 24 is not an affine symmetry-group order here.

### Frieze and divisor dictionaries

The same homogeneous-column computation used in the [marked-score frieze/tournament simplex](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/m3c-marked-score-frieze-and-tournament-simplex.md) separates invariant comparison from a missing mark. For vectors (w_i,A/w_i), the determinant is A(w_i/w_j−w_j/w_i). Dividing by the new common area leaves this invariant under every positive diagonal scale. Thus all the determinant signs, and even every normalized determinant, miss legal versus illegal physical scale: they encode log-width **differences**, whereas collision at an externally fixed scale uses log-width **sums**. One absolute log-width mark or the equivalent scale suffices to restore what the normalized frieze forgets. This is an instance of the atlas's [divisor symmetry and unit quotient](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/divisor-symmetry-unit-quotient), but the two different operations should not be identified.

For any subset of divisors of A, write A=∏p^e_p and a wall r=A/∏p^b_p. On the full divisor grid the number of ordered pairs contributing to it is ∏p [1+min(b_p,2e_p−b_p)] when 0≤b_p≤2e_p, otherwise zero. The wall is an exponent-box reflection u↦b−u; the diagonal fixed point exists iff every b_p is even. A physical layout keeps only the chosen widths, so attaining a large full-grid count does not create a large layout wall.

### Short replay for the wall spectrum

Read widths in CSV order. The area in the loop is the primitive area; x did not scale when obtaining the primitive coordinates.

```python
import collections, csv, fractions, sys
with open(sys.argv[1], newline="") as fp:
    W = [int(row["width"]) for row in csv.DictReader(fp)]
walls = collections.defaultdict(list)
for i, u in enumerate(W, 1):
    for j in range(i, len(W)+1):
        walls[fractions.Fraction(4435200, u*W[j-1])].append((i,j))
assert collections.Counter(map(len, walls.values())) == {1:228, 2:30, 3:4}
assert walls[1] == [(1,11),(2,18)] and walls[2] == [(4,14)]
assert fractions.Fraction(1,2) not in walls
assert fractions.Fraction(275,672) not in walls
```
