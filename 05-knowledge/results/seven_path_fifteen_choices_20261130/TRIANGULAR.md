# A Fibonacci family of distinct classes inside the triangular board

**PROVED.** On the prescribed path $0\to1\to\cdots\to n-1$, begin with every chord forward. Reverse some shortest chords to point $i+2\to i$, with no two consecutive start positions. At every order $n\ge1$ this produces exactly $F_n$ different ordinary tournament isomorphism classes, each with a unique chosen board in this family. All of its Hamilton path counts are powers of three. The full presentation fibre and the number of its reflection-fixed blue tilings admit a separate exact evaluation.

The [gap-pair dictionary, THM-830](../../../01-canon/theorems/THM-830-b3-deletion-deck-mirror-current-calculus.md) sends a tile $i,j$ to the pair of path gaps $i,j-1$. A shortest reversed arc is a domino on adjacent gaps. Thus the chosen boards are monomer-domino tilings of the $n-1$ path gaps. The one-site overlap where successive dominoes touch was already treated by the [two-chord calculation](../chanpak_tournament_sl2_20261124/SPINE-STABILIZER.md). A run of consecutive dominoes is an all-parts-two case of [Moon's interval chains, THM-4744](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md). We use its product law and rigidity. The result here identifies the distinct classes, their *whole* fibres, their blue members and the two orders where the size of this family equals the number of ambient free coordinates.

## Class and path polynomials

Reading across the gaps, uniquely write the tiling as
$$
 D^{r_1}M D^{r_2}M\cdots M D^{r_t},\qquad r_i\ge0 .
$$
Every monomer gap separates two strongly connected components. The $r$ dominoes of a run give overlapping directed triangles on $2r+1$ vertices and hence one strong component. An empty run gives a singleton. Consequently the ordered component sizes are exactly the odd composition $(2r_1+1,\dots,2r_t+1)$ of $n$. Distinct compositions give distinct classes since isomorphisms preserve the component order. Conversely every odd composition occurs. The number of boards is $F_n$, with $F_1=F_2=1$, by the monomer-domino recurrence. They form the usual Fibonacci cube under adding or removing a single domino, as an induced subgraph of the binary free-arc cube.

Write $k=\sum_i r_i$, $a=\#\{i:r_i=1\}$, and $e=k-a$. For the resulting tournament $T$,
$$
  H(T)=3^k,\qquad |\operatorname{Aut}T|=3^a,\qquad
  f(T)=H(T)/|\operatorname{Aut}T|=3^e.
$$
Indeed an isolated domino component is a directed triangle. Each run of $r\ge2$ is rigid. Its score multiset in the natural order is $2r-1,2r-1,2r-2,\ldots,2,1,1$. The internal arc orders each pair of tied vertices. Component automorphisms act independently. The formula counts all boards in the ordinary fibre, including those outside this selected family. In particular the family includes every single-presentation class, since the strong one-presentation alphabet consists of the singleton and the directed triangle. [THM-4741, single-view classes](../../../01-canon/theorems/THM-4741-presentation-counts-single-view-classes-are-k1-c3-stacks-rotation-inequality-and-forbidden-fibre-sizes-7-and-21.md)

With $x$ for vertices, $u$ for the number of dominoes and $v$ for the exponent of the full fibre, the class series, including the empty class, is
$$
  \left(1-x-ux^3-\sum_{r\ge2}u^rv^r x^{2r+1}\right)^{-1}.
$$
The unrestricted presentation mass series on this class family is obtained by setting $u=1,v=3$. The coefficient of $u^k$ in the *unweighted by fibre* order-$n$ class polynomial is $\binom{n-1-k}{k}$, since $k$ dominoes and $n-1-2k$ monomers can be ordered arbitrarily.

## Why reflection counts a square root

For any Moon interval chain with consecutive rod widths $d_i\ge2$, the boundaries of the rods support the backward arcs. The following explicit path encoding refines the Moon count. Each rod has a zero letter for an unused backward arc, or one of $2^{d_i-1}$ nonzero letters recording the subset of its interior vertices that occur before its descending boundary segment.

To invert the encoding, group the selected backward arcs into contiguous selected runs. Within a run all the boundary vertices appear consecutively in descending order because at every shared interior boundary the specified incoming and outgoing edges force both its neighbours in the path. The remaining interior vertices of the run occur in increasing order before or after that descending segment, as indicated. No forward step between interiors or between an interior point and the appropriate end of the segment is forbidden. Across every gap of an unused rod there is no used edge returning right to left. Hence all paths traverse these sections in their natural order. Its nonempty interior forces a separation between the ends of every unused backward arc, so the constructed list cannot accidentally use the unavailable forward arc either. These operations are inverses.

If the width word is palindromic, positional reflection of the vertices is an anti-automorphism. On the encoded paths its induced action reverses the letters. Each zero stays zero and each selected subset becomes its reflected complement in the interior. Each mirrored pair of rods therefore gives $1+2^{d_i-1}$ free choices. If there is a middle rod of width $d$, its fixed-letter count is one when $d-1$ is odd, and $1+2^{(d-1)/2}$ when $d-1$ is even. Indeed a selected subset must choose one point of each mirror pair, which is impossible when there is a fixed interior point. For a rigid chain this directly counts blue presentations. For the nonrigid triangle there is one presentation and one path fixed by the stated reflection.

In the domino family, reflection reverses the component composition. A palindrome is self-converse. In a mirrored pair of components each presentation on the left forces the right. The middle $r$-domino component, when present, has $3^{\lfloor r/2\rfloor}$ blue presentations. Consequently every self-converse class in this family has exactly
$$
                   b(T)=3^{\lfloor e/2\rfloor}
$$
blue presentations in its fibre of size $3^e$. Every nonpalindrome gives a converse pair with merged mass $2\cdot3^e$ and no blue presentations. In particular an even-order palindrome here necessarily has pairs of odd-size components and therefore has a square fibre mass.

## Which count equals 21

| Tournament order | Free arc coordinates | Selected distinct classes | Ordinary full fibre sizes (size × number of classes) | Total presentations over these classes |
|---:|---:|---:|---|---:|
| 4 | 3 | 3 | 1 × 3 | 3 |
| 7 | 15 | 13 | 1 × 9, 9 × 3, 27 × 1 | 63 |
| 8 | 21 | 21 | 1 × 13, 9 × 6, 27 × 2 | 121 |
| 10 | 36 | 55 | 1 × 28, 9 × 18, 27 × 6, 81 × 3 | 595 |

At seven the merged masses within this family are 1 on three nodes, 2 on three nodes, and 9, 18 and 27 on one node each. At eight there are exactly 21 ordinary classes in the family. At ten exactly $\binom72=21$ of its 55 ordinary classes have the common Hamilton path count nine. In both examples 21 counts distinct classes. For the *single* class with 27 paths in the seven-site family, its 27 presentations include just three blue ones.

The positive triangular Fibonacci numbers $1,3,21,55$ have two readings here. They count all arcs on $2,3,7,11$ vertices, hence all free-arc coordinates on $3,4,8,12$ vertices, respectively. They also count this family at Fibonacci indices $1$ or $2$, then $4,8,10$. At the same order the ambient free-coordinate count and family cardinality coincide precisely at 4 and 8. Check through 8 directly. Thereafter $F_9=34>\binom82$ and the successive Fibonacci increments $F_{n-1}$ exceed the triangular increments $n-1$ for every $n\ge9$. [Luo Ming's classification](https://fq.math.ca/Scanned/27-2/ming.pdf) · [Prior switching-dimension interpretation](../monster_105_anchor_boundary_20261129/README.md)

## The squarefree condition on arbitrary merged masses

The same component argument gives a reduction beyond this example. For any squarefree odd $m>1$, write $S_m(z)$ for the order series of strong self-converse classes with presentation mass $m$. Then the order series for **all merged nodes of mass $m$** is
$$
                         \frac{S_m(z)}{1-z^2-z^6}.
$$
Indeed any odd-mass node must be self-converse. Its mirrored component pairs contribute squares of their ordinary presentation masses, so all those masses must equal one. The center is necessarily a single strong self-converse class of mass $m$. The freely chosen left flank is an ordered word on singleton and triangle components. Its right flank has been forced, doubling the vertex contribution of every letter. This transfers [THM-4930's squarefree-center mechanism for raw counts](../../../01-canon/theorems/THM-4930-eternal-colours-which-odd-path-counts-are-ever-self-converse.md) to the presentation observable, where triangles as well as singletons are neutral. For $m=7,21$ the strong series vanish by [THM-4812, presentation omissions at all orders](../../../01-canon/theorems/THM-4812-presentation-fibres-7-and-21-are-absent-at-every-order-orbit-product-lemma-vertex-transitive-lemma-closed-window.md).

## One physical flip out of the family

**FINITE-EXACT.** Take every chosen board at each order from 3 through 14 and allow the reversal of any one arc, including prescribed path arcs even when the initial marked path breaks. The only ordered height changes of absolute size two are $1\to3, 3\to1, 3\to5, 9\to11, 27\to29$. The last first occurs on seven vertices, with reversed arcs $2\to0,4\to2,6\to4$ initially. Reversing $2\to3$ gives 29. This bounded search permits the final class to leave the family. Unit edges entirely inside the family can only connect heights 1 and 3, since all its heights are powers of three. The scope of the exit census ends at fourteen and gives no all-order restriction on such exits.

From this directory compile TRIANGULAR.cpp with a C++17 compiler at optimization level 3 and run the executable. The program computes literal old path counts on every subset and uses their end/start counts to find every flip change. A pair of ordered covering paths, the first ending at $i$ and second starting at $j$, becomes a path using $i\to j$ in precisely the tournament with that arc direction. Subtract the two counts to read the effect of reversing the arc. [General missing-arc identity](../paley_history_polynomials_20261130/SEAM.md)

## A single closing arc sends all two-rod histories to one height

**PROVED.** In a Moon chain of at least two rod widths $d_1,\ldots,d_t\ge2$ on $0,\ldots,N$, $N=\sum d_i$, reverse the physical outer arc $0\to N$. This loses zero paths. The gain is at least
$$
                    \tfrac12\left(\prod_{i=1}^t(2^{d_i}-1)-(-1)^t\right).
$$
It is exact for two rods. Thus for every $a,b\ge2$, $a+b=N$, there is a single ordinary arc flip
$$
 (2^{a-1}+1)(2^{b-1}+1)\quad\longrightarrow\quad 3\cdot2^{N-2}+1 .
$$
All the upper tournaments at this order are strong and rigid. The $N-3$ ordered splits give $N-3$ distinct upper isomorphism classes. For each reversed pair of unequal widths the upper classes are converse, and the equal split, when available, gives a self-converse class.

To see the zero loss, suppose an old path uses $0\to N$. Every rod must use its backward arc. An unused rod has an interior vertex with no used backward step across either of its nearest cuts. That vertex must lie after 0 and before $N$ in the path, contrary to adjacency. Using every rod forces the entire descending boundary segment from $N$ to 0, which rules out the adjacency again.

Count new paths that use $N\to0$ as their *only* backward step. They consist of an increasing first list ending at $N$ and an increasing second list starting at 0. Give each vertex the color of its list. The boundary colors start with the second color at 0 and end with the first at $N$. If both ends of a rod are in the same list, at least one interior vertex must be in that list to skip the forbidden forward arc. With different end colors every interior assignment works. This gives the local transfer matrix
$$
 \begin{pmatrix}2^{d-1}-1&2^{d-1}\\2^{d-1}&2^{d-1}-1\end{pmatrix}
$$
with common eigenvectors and eigenvalues $2^d-1,-1$. Its product's off-diagonal entry proves the bound. With two rods the old backward arcs are $a\to0$ and $N\to a$. A path already using $N\to0$ cannot use either, so the count is exact. Adding the old Moon product gives the asserted common upper height.

Strong connectivity follows from the forward spine and $N\to0$. For $N\ge5$ the upper outdegrees are $N-i$ for $0<i<N$, together with $N-2$ at 0 and 2 at $N$. Each tied pair $\{0,2\}$ and $\{N-2,N\}$ is ordered even across the different splits: the uniquely identified vertex 1 separates the first by its opposite contacts, and $N-1$ separates the second. All vertex labels are therefore identifiable across all the upper classes. The extra backward-arc endpoints recover $a$. At $N=4$ there is only the split $2+2$; the upper tournament has 13 paths, so its automorphism order divides both 13 and $5!$, giving rigidity. Reflection of the labelled order reverses the two widths and all arrows.

At seven vertices the distinct strong upper classes all have 49 paths. The split $3+3$ arrives from 25; the two unequal splits $2+4$ and $4+2$ arrive from 27. This produces a genuine common integer destination from different lower heights, with the two unequal upper tournaments merged by converse.

**PROVED.** For every integer $p\ge4$ the closest midpoint of these two-rod flips to $E_p=2^{p-1}(2^p-1)$ occurs uniquely at $a=b=p$, and exceeds the target by $2^p+1$. Indeed
$$
 \mu(a,b)=2^{N-1}+1+2^{a-2}+2^{b-2}.
$$
For $N\ge2p$ the least value occurs at $N=2p$ and the equal split, by convexity and monotonicity. For $N\le2p-1$ the greatest value is at $N=2p-1$ and one width 2. It is $2^{2p-2}+2^{2p-5}+2$, leaving a deficit $7\cdot2^{2p-5}-2^{p-1}-2>2^p+1$. At exponent 61 even the closest flip, on 123 vertices, misses the midpoint by exactly $2^{61}+1$. Its gain itself is large. The positive signs of both width contributions explain the obstruction.

Run [TRIANGULAR-RODS.py](TRIANGULAR-RODS.py) with Python 3 for every connected rod composition on up to twelve vertices and the exact midpoints through exponent 18.
