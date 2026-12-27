# Exact signed children, sevenfold Fermat counts and the branch through 15

**PROVED with FINITE-EXACT certificates.** Let a height be a directed
Hamiltonian path count of a tournament. The following are actual heights.

* $7\cdot2^m+b$ for every $m\ge1$ and odd $1\le b\le21$ except the
  value 21. In particular $7(2^m+1)$ occurs for **every** $m\ge2$.
* $N$ and $7N$ throughout both of the following intervals, with integer
  exponents and odd offsets.

| $N$ | exponents | offsets |
|---|---:|---:|
| $63\cdot2^n+b$ | $n\ge10$ | $-79\le b\le79$ |
| $105\cdot2^n+b$ | $n\ge8$ | $1\le b\le199$ |

The constructions use $n+O(1)$ vertices in the second table. For every
such $N$ the whole sequence $7^a N$ is attained, $a\ge0$, by multiplying
either initial height by powers of 49. An ordinal sum multiplies counts
because a path visits the two blocks consecutively. The checker verifies
a board of height 49. These are bounded intervals repeated at every
larger binary scale. They leave unrestricted prime targets open.

## The coefficient that survives a long empty gap

The [single backward arc](../05-knowledge/results/fermat_factor_split_chan_pak_20261208/README.md)
gives $2^m+1$ for $m\ge1$. The
[one-apex signed moves](../05-knowledge/results/chanpak_signed_doubling_3_11_20261207/README.md)
have only finitely many junctions under exterior growth.
We let the small rooted tournament vary from offset to offset.
The same height can then be used in several different surgeries.

Use the [registers](torus-return-heights.md) $h,e,u,g$ of a rooted
core. These count all paths, paths ending at the root, paths after
allowing all arcs into the root, and paths after deleting it.
Append a sink for letter P and a vertex beating only the root for K.
The updates are $(h,0,2u,g)$ and $(h-e+u,g,2u-g,g)$.
First put $r\ge1$ sinks, then read the bits of an odd $t>0$ from low
to high, using K for one and P for zero. The height is
$$
 H=ut\,2^r+h-gP(t),\qquad
 P(t)=\sum_{i<j}t_i t_j(2^{j-i-1}+[j=i+1]).
$$
Indeed the sinks clear $e$ and multiply $u$ by $2^r$. Each K at
position $i$ subtracts $g$ from the next free-entry register, costing
$2^{j-i-1}g$ at a later K at $j$. Adjacency costs a further $g$ from
the endpoint register. Thus the binary graph enters as a fixed finite
evaluation. Factor $ut=s2^z$ with $s$ odd. We may read every
$H=s2^n+b$ with $n>z$ and $b=h-gP(t)$.

For example, take the nine-vertex word
`110011011110111111011111111111100111` in lexicographic pair order
$a<b$, one meaning $a\to b$, labelled from 0. At root 2 one gets
$(h,g,u)=(781,129,2048)$. Now $t=7$ gives $P(t)=6$, whence
$$
 781-6\cdot129=7,\qquad H=7(2^{r+11}+1).
$$
This gives a single board prescription for every exponent from 12
onward without assuming anything about primality.

**Replay.** Run
`python3 -B 04-computation/experiments/torus_odd_forest.py`.
Each [certificate row](../04-computation/experiments/torus_odd_forest.txt)
has $s,b$, the core word, root, $t,z$. The
[checker](../04-computation/experiments/torus_odd_forest.py)
computes all three counts by subset recursion and verifies both
coefficient equations for all 448 rows. It expands five sample words
independently and checks the two interval thresholds. For slope seven
it covers every exponent through the relevant $z$ using other rows
and the separate core of height 67, excluding the genuine obstruction
21. Search used core orders 3 through 9 with odd $t\le63$.
Only the included certificates are needed. No search optimality is claimed.

## Forest coordinates and the role of 63

On positive odds $H=2x+1$ the maps $2H-1,2H+1$ append bits
$0,1$ to $x$. Remove the self-loop at 1 and delete 7 and 21, the
[known exclusions, THM-1370](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md).
The resulting address forest has precisely the roots $1,13,15,41,43$.
This is an arithmetic statement about candidates.

For $m\ge3$, $7(2^m+1)$ has successive parents
$7\cdot2^{m-1}+3$, $7\cdot2^{m-2}+1$, and then the same latter form
down to $15$. Every vertex on this ancestry is now realized.
At $m=2$ the parent of 35 is 17 instead, in component 1.
Thus every Fermat number $F_j=2^{2^j}+1$ and its sevenfold multiple
occur for $j\ge1$, regardless of compositeness. For $j\ge2$ the two
lie in components 1 and 15. The first Fermat number 3 fails at
$7F_0=21$. At $j\ge1$, $F_j=1^2+(2^{2^{j-1}})^2$ whereas $7F_j$
cannot be two squares. Indeed $7\nmid F_j$ by the order three of
2 modulo 7, and $7\mid a^2+b^2$ forces both divisible by 7.
The sum-of-squares criterion alone would discard a realized branch.

At $63\cdot2^n\pm1$ both full signed trees through depth five are
realized together with seven times every vertex. The tree at
$105\cdot2^n+1$ reaches depth six with the same property.
Indeed the depth-$d$ offsets from $+1$ are all odds from 1 through
$2^{d+1}-1$, and from $-1$ their negatives. This permits exact
re-encoding at each node. The sevenfold copies use the edges
$Y\mapsto2Y\pm7$. The witnesses need not share an induced parent.

## Collatz in the same coordinates

For ordinary $x\mapsto3x+1$ on odds and $x\mapsto x/2$ on evens,
$H=2x+1$ gives $3H$ at $H\equiv3\bmod4$ and $(H+1)/2$ otherwise.
Tripling always lifts by ordinal sum with a directed triangle.
The halving step needs a new witness. Starting from $7(2^m+1)$
for $m\ge16$, the next seven heights are
$$
21\cdot2^m+21,\quad21\cdot2^{m-1}+11,\quad
63\cdot2^{m-1}+33,\quad63\cdot2^{m-2}+17,\quad
63\cdot2^{m-3}+9,\quad63\cdot2^{m-4}+5,\quad63\cdot2^{m-5}+3.
$$
Four further rounds of three steps also lift. Write
$D_j=63\cdot3^j$ and $q=m-5-2j$. From $D_j2^q+3$ one goes to
$D_{j+1}2^q+9$, then $D_{j+1}2^{q-1}+5$, then
$D_{j+1}2^{q-2}+3$ for $0\le j<4$. The extra rows verify the two
halved offsets at every required exponent. Thus the first nineteen
steps lift uniformly, with no claim of stopping at that boundary.
Universal contraction on realized heights would already fail since
the parent of 13 is 7. Re-encoding at the five roots remains essential.
