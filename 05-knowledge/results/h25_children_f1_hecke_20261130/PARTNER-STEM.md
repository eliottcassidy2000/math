# A sevenfold companion from 175 to the rooted 2079 board

**FINITE-EXACT.** One labelled path visits all nine sevenfold multiples of the prefix $25,27,29,33,41,59,93,161,297$. Each step between target heights costs at most two elementary tournament moves. The whole companion uses twelve arc flips and two new vertices. Its last board equals $B(E,0,1)$ on the actual labels of the rooted construction, where $E$ has outgoing rows $(246,172,120,241,226,192,130,4)$. Appending a spacer thereafter gives the sevenfold left child in one move. [Rooted proof and independent height code](CHILDREN.md)

The labels come from $0,\ldots,9$. A set edge bit $j(j-1)/2+i$ ($i<j$) means $i\to j$. Ignore edge bits incident to labels absent from the vertex mask. The initial vertex set is $\{0,1,2,3,5,6,7,8\}$. On insertion supply the new label's outgoing neighbors among the old labels as listed.

| Base height | Companion | Vertex mask | Edge mask | Moves from previous row |
|---:|---:|---:|---:|---|
|25|175|495|17488745753396|Initial board|
|27|189|495|17523105492788|Flip $(0,5),(7,8)$|
|29|203|495|17523105496886|Flip $(0,2),(2,5)$|
|33|231|495|17523172605750|Flip $(5,7)$|
|41|287|495|17523172867894|Flip $(3,6)$|
|59|413|511|17523441303350|Flip $(0,8)$ and insert 4 beating $\{0,1,5,6,7,8\}$|
|93|651|1023|17523458080566|Flip $(3,7)$ and insert 9 beating $\{0,8\}$|
|161|1127|1023|17523458080631|Flip $(0,1),(0,4)$|
|297|2079|1023|35115644157815|Flip $(0,6),(8,9)$|

**PROVED continuation.** At the last board, label 8 is the spacer and 9 the terminal. The core response is $R(E,0)=952$, so inserting $j\ge0$ additional ordered spacers gives
$$
 H\big(B(E,0,1+j)\big)=175+952\cdot2^{1+j}=7(25+272\cdot2^j).
$$
The two one-digits give $189=2\cdot175-161$ and $413=2\cdot287-161$. The other six transitions and the subsequent spacer insertions realize $y\mapsto2y-175$. The two-move bound is for these particular waypoints; intermediate flip heights are unrestricted. The unscaled and sevenfold tournaments are separate marked boards.

**Reproduction.** Run this snippet in the directory containing this file. It reads the nine masks directly from the table, checks every target and endpoint, and checks the actual inherited arcs in each move.

~~~python
from itertools import combinations
from pathlib import Path
from children import PORTS, gap, height

boards = []
heights = []
for row in Path("PARTNER-STEM.md").read_text().splitlines():
    if not row.startswith("|") or not row[1:2].isdigit():
        continue
    h, multiple, active, mask = map(int, row.split("|")[1:5])
    labels = [i for i in range(10) if active & (1 << i)]
    out = {i: set() for i in labels}
    for i, j in combinations(labels, 2):
        if mask & (1 << (j*(j-1)//2+i)):
            out[i].add(j)
        else:
            out[j].add(i)
    rows = tuple(sum(1 << k for k, j in enumerate(labels) if j in out[i])
                 for i in labels)
    assert height(rows) == multiple == 7*h
    boards.append(out)
    heights.append(multiple)

assert len(boards) == 9
assert [2*a-b for a,b in zip(heights, heights[1:])] == [161,175,175,175,161,175,175,175]
flips = [[(0,5),(7,8)], [(0,2),(2,5)], [(5,7)], [(3,6)],
         [(0,8)], [(3,7)], [(0,1),(0,4)], [(0,6),(8,9)]]
added = [set(), set(), set(), set(), {4}, {9}, set(), set()]
for a, b, f, new in zip(boards, boards[1:], flips, added):
    assert set(a) <= set(b) and set(b)-set(a) == new
    assert [(i,j) for i,j in combinations(a,2)
            if (j in a[i]) != (j in b[i])] == f
assert boards[5][4] == {0,1,5,6,7,8}
assert boards[6][9] == {0,8}
assert rows == gap(PORTS[2][0], 0, 1)
~~~
