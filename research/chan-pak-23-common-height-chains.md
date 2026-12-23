# Exact heights through three Pollock rungs with all four edges certified

**FINITE-EXACT.** For an integer \(x\) and even \(e>2\), consider four
heights
\[
 \begin{array}{c|cc}
 &0&1\\\hline
 0& x & x+2\\
 1& x+e & x+e+2 .
 \end{array}
\]
An edge certificate consists of two strong tournaments differing in
one apex contact and realizing the indicated ordinary Hamiltonian path
counts. We require certificates for **all four sides**. Different
edges may realize a shared count by different tournaments. The
[physical squares](chan-pak-23-pollock-contact-squares.md) impose the
stronger requirement of two fixed switches on the same board.

## From 23 to a common parent

Start with the single change \(1021\to1121\), giving 23 and 25.
Use a directed edge between apices \(a\to b\) and letter \(2u+v\)
for their respective win bits against the indicated ordinary vertex.
There are edge certificates for every sibling pair \(9x,9x+2\) for
**four** successive steps starting from each seed. In particular
all 32 final values
\[
 9^4s+2\sum_{i=0}^3 b_i9^i,\qquad
 s\in\{23,25\},\quad b_i\in\{0,1\},
\]
occur, from 150903 to 165665. The sibling words at the first step are
\(122012\to122112\) and \(20013322\to20013222\).

A different route takes \(9\cdot25=225\), then three certified
increments to 227, 229, 231, then \(9\cdot231=2079\) and one more
increment to 2081. This selects a parent where the two branches
survive at **both** of the next two transitions.

## The four edges at every node

Use \(a'=3a+1\), and put \(e=F(a)=45a(3a+1)/2-1\) as in the
[Pollock ladder](chan-pak-pollock-and-the-ternary-ladder.md).
The table lists the left columns of the squares. Add two to either
height to obtain its right neighbor.

| \(a\) | \(e\) | Corrected \(x\) | Before correction \(g=x+e\) |
|---:|---:|---:|---:|
| 3 | 674 | 2081 | 2755 |
| 10 | 6974 | 18729, 18731 | 25703, 25705 |
| 31 | 65564 | 168561, 168563, 168579, 168581 | 234125, 234127, 234143, 234145 |

Every displayed \(x\) at the first two rungs has both children
\(x'=9x+d\) with \(d\in\{0,2\}\). The integers before correction satisfy
\[
                  g'=9g+270a+98+d
\]
since \(F(3a+1)-9F(a)=270a+98\). Thus after the correction the exact
integer residual \(x'-9x-d\) is zero. At the first node, for example,
the pair \(122301232\to122301222\) on a transitive spine realizes
\(2081\to2755\). On a second transitive spine
\(1112011332\to1113011332\) gives \(2755\to2757\).
The two other sides use a directed triangle within the spine.

A second chain has the following three pairs with *transitive* spines
for all three changes by \(e\).

| \(x\) | \(x+e\) | Lower word | Upper word |
|---:|---:|---|---|
| 1241 | 1915 | 101102230 | 101302230 |
| 11169 | 18143 | 11001303002 | 11003303002 |
| 100523 | 166087 | 113132330101 | 133132330101 |

Here the successive digits are 0 and 2. The other three edges at each
rung also have certificates, allowing a small nontransitive block.
The [earlier reset](chan-pak-pollock-branch-reset.md) transports counts
by expanding triangles. The extra requirement here is that one can
also move from each corrected count to the corresponding uncorrected
one, including the right column, by reversing a single contact.

## Reproduction and scope

The [checker](../04-computation/experiments/chan_pak_23_common_height_chains.py)
stores the 71 distinct edge certificates. Its entry at \((x,d)\)
lists block order, reversed arc mask, zero-based position of the
block in the spine, and both words. All ordinary comparisons go
forward except within that consecutive block of at most six vertices.
Within the block, bit zero refers to the first pair in lexicographic
order, a set bit reversing the arc. Order zero gives a transitive spine.
The checker constructs both adjacency matrices, tests mutual reachability,
checks the unique changed edge and recomputes both counts by extending
a path through each remaining outneighbor, with empty remainder worth
one. It then checks every edge and the arithmetic of both branches.
No search or approximation is involved in replay.

    python3 -B 04-computation/experiments/chan_pak_23_common_height_chains.py

**OPEN.** Equality at a count lets us choose a different presentation
before taking the next edge. It need not preserve an interface for
further steps. These certificates give neither an indefinite iteration
nor the freedom to prescribe an arbitrary parent. Even indefinitely
iterating these two digits alone would leave most base-nine residues
uncovered.
