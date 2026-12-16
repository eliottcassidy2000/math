# The 64 Sudoku shadows and the 64 size-five tournament tilings

This uses [Euler's four-way residue fiber](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md), the [merged metagraph's path marking and converse convention](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/05-knowledge/results/metagraph_20261020_closed_open_tilings_pure_blue_alphabet.md), and the [triangular codec](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/04-computation/tournament_media_codec.py). It distinguishes geometric reflection, arbitrary bit operations, and forgetting the marked path.

## An exact six-bit and 8×8 dictionary

For each Sudoku residue a=0,1,2, a valid-looking class is either {0,1,2} in its high digits, or {b,b,b} for b=0,1,2. Write these four states as 00,01,10,11 in any order with 00 reserved for the distinct state. Thus the 64 marked columns form three named copies of F_2². The error indicator on one is OR of the two bits, not XOR.

For size-five tilings keep 0→1→2→3→4. The six free chords in order are

    (02,03,04,13,14,24).

A bit is 1 if that chord points backward. In general the free chord (i,j) with j≥i+2 maps to the strictly upper matrix cell (i,j−1) of an (n−1)×(n−1) square. For n=5, identify the resulting six cells with the six edges on the four gap indices. The three perfect matchings of K4 give the natural pair chart

    (02,24), (03,14), (04,13).

The opposite triangle can hold a second, independent column, and the diagonal carries four free comparison marks. A 4×4 binary square therefore stores two named 64-state columns and four bits. Embed it as the leading 4×4 corner of the 8×8 square. In that larger square, upper and lower halves are independently 28-bit size-nine tilings, with eight more diagonal bits: 64 bits, **not** 64 tilings. The leading corner pairs two smaller tilings; data outside it do not vanish. This is the path-based square codec. The [shared-apex Zeckendorf convention](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/05-knowledge/results/gauss_zeckendorf89_tournament_two_tilings_gilbreath_finite_carry_20261212.md) puts the diagonal on a common apex star instead. The counts match, but it is a different prescribed marking.

In the natural pair chart, path reversal plus converse swaps bits inside precisely the first two pairs and fixes the third pair. On each swapped Sudoku fiber this interchanges two single-symbol triples, fixes the remaining triple and fixes the distinct state. Thus it really is an arithmetic-fiber relabeling and has 4·4=16 fixed columns. In the square the action is anti-diagonal reflection J M^T J, leaving each triangular half in place. Main transpose instead swaps the two column records. Full chord complementation is different: it exchanges 00 with 11 in every pair, so it never preserves the all-clean column. The within-pair XOR only distinguishes {01,10} from {00,11}; it aliases a corrupt triple with a clean fiber.

A named matrix multiplication test reads precisely the missing coordinate. Over F_2, if E_(j,k) is a matrix unit, (M E_(j,k))_(i,k)=M_(i,j). Consequently a summary usable for all future products and all marked output tests cannot merge any two different 4×4 inputs (16 bits) or any two different 8×8 inputs (64 bits). This is not a lower bound for fixed multipliers or summaries answering just validity. In a 4×4 block product the outer corner learns the other two contact blocks via A_01 B_10; throwing those away does not commute with multiplication.

## What the ten merged nodes actually forget

The merged node is the ordinary tournament isomorphism class up to converse, discarding the distinguished Hamiltonian path. Encode a three-residue fault support by the three OR bits. The transitive node is a singleton with support zero, so the quotient retains overall validity in the chosen chart. It does not retain the locations, or even the number, of bad residues. For instance natural-pair supports 2 and 7 occur in the same merged class of size 13. The table gives the minimum ten-bit arc word over all relabelings and their converses, the raw fiber size, and the possible support masks in the natural pair chart:

```text
key  tilings  supports
  0   1  0
  2   2  1
  8  10  2,3,5,6,7
  9   1  4
 64   9  4,7
 66   9  1,3,5,6,7
 72  11  3,5,6,7
 80   5  4,7
 81  13  2,3,5,6,7
200   3  3,5,6
```

Three extra binary bits are necessary and sufficient in the worst class to recover the natural support from the merged node (up to five possibilities). Four bits are necessary and sufficient to recover the entire original column (up to 13 possible tilings), regardless of the pair chart.

There are 15 ways to pair the chords, exactly three invariant as a partition under reflection. Among all 15 the best worst-class support ambiguity is **four**. The unique minimizing pairing is

    (02,03), (04,13), (14,24).

It is still equivariant if physical reflection is allowed to swap the first and last residue classes. It needs only two binary bits atop the merged node to recover the three named support bits. If reflection is required to preserve each residue class individually, only the natural pairing is available and the worst ambiguity really is five. These side labels identify ranks in each fiber's support list; they are not claimed to be two fixed raw arc probes.

Here is a small exact replay, including the optimization:

```python
from itertools import permutations
P=list(permutations(range(5)))
E=[(0,2),(0,3),(0,4),(1,3),(1,4),(2,4)]
def key(m):
    a=[[0]*5 for _ in range(5)]
    for i in range(4): a[i][i+1]=1
    for i,(x,y) in enumerate(E): a[x][y]=1-(m>>i&1)
    for x in range(5):
        for y in range(x+1,5): a[y][x]=1-a[x][y]
    z=[]
    for p in P:
        w=0
        for i in range(5):
            for j in range(i+1,5): w=2*w+a[p[i]][p[j]]
        z.append(min(w,1023-w))
    return min(z)
def pairs(I):
    if not I:
        yield ()
    else:
        a=I[0]
        for b in I[1:]:
            for rest in pairs(tuple(x for x in I if x not in (a,b))):
                yield ((a,b),)+rest
keys=[key(m) for m in range(64)]
assert sorted(keys.count(g) for g in set(keys))==[1,1,2,3,5,9,9,10,11,13]
def budget(P):
    d={}
    for m,g in enumerate(keys):
        support=sum((1<<i) for i,(x,y) in enumerate(P)
                    if m&((1<<x)|(1<<y)))
        d.setdefault(g,set()).add(support)
    return max(map(len,d.values()))
assert budget(((0,5),(1,4),(2,3)))==5
assert [p for p in pairs(tuple(range(6))) if budget(p)<=4]==[((0,1),(2,3),(4,5))]
```

## Side labels versus physical probes

At the same time [Euler counted the defect planes of the separate 8×8 address table](https://github.com/eliottcassidy2000/math/blob/c2cdc7707d5d80756c6bb9dd5281eef4422c6a51/research/sudoku-tournament-64-tilings-eight-square-and-quotient.md). That table uses row and column addresses of three bits each to range over single states. The binary matrix above uses its 64 cells as independent data channels. Those are two useful, different 8×8 interpretations.

After merging, suppose the side readings must be a **fixed bank of XORs of raw chords** rather than arbitrary node-dependent labels. For a pairing P let F_P contain every m XOR m' from two tilings in the same merged class with different support. The kernel of the bank must avoid F_P, and that condition is sufficient. In the natural matching the only nonzero differences outside F_P are 22 and 41, so no two-dimensional kernel is possible (22 XOR 41 = 63 is forbidden). Neither vector is a coordinate unit. Thus exactly **five fixed XOR reads** or **six fixed individual chords** are necessary and sufficient in this chart. The two other reflection-stable charts also require at least five fixed XORs. This remains true for the chart that needed just two arbitrary side bits: its allowed nonzero differences are {1,2,16,22,32,41}, no two of which sum within that set. That chart needs only five raw chords, since one may omit coordinate zero.

Across all 15 charts, exact fixed XOR ranks are four (four charts) and five (eleven charts). No unrestricted pairing gives three fixed XORs. One can reproduce these ranks by enumerating subspaces via a list of kernel basis vectors x, extending V to V union (x XOR V) only if all new elements are outside F_P. A raw-chord bank corresponds to a coordinate kernel. So geometric symmetry is attained, but the binary side labels cannot automatically be implemented as low-rank physical comparisons.

Related archive routes: the [mod-nine phase ladder](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/05-knowledge/results/twenty_aliquot_mod9_clock_and_tilings_20261204/README.md) has a different 8×8 refinement (the 28 chords become 1+9+9+9); the Zeckendorf rectangle separates true equal-boundary coordinates from independent rectangular contacts; the closed/open pure-blue archive separates reflection from taking an isomorphism class. None implies that multiplication of quotient nodes is well defined without restoring the lost marks.
