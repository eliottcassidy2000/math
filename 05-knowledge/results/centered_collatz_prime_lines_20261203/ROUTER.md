# A source-colored arithmetic step as one directed metagraph line

**PROVED using finite exact witnesses.** Classify a signed integer $x$ by the primality of $|4x+1|$. At $x=n>0$ this reads $4n+1$, and at $x=-n<0$ it reads $4n-1$. Give primes state $P$ and composites state $C$. Restrict to nonzero $x$, or explicitly call the second state *nonprime* if $x=0$ is included. Color an arithmetic arc according to its **source**. There is an order-eight metagraph representation in which every step of every such signed Collatz walk traverses one genuine line in its native open-to-closed direction. This is a map of colored directed graphs. Its construction also works with any directed binary-classified input graph.

## The four lines

A tiling records one backwards bit for each nonconsecutive pair of positions in its directed Hamiltonian path. Complement all free bits to traverse a line. The end at which the first-to-last corner points forward is *open*, and the other end is *closed*. The line is blue exactly when its tiling is fixed by positional reflection $(i,j)\mapsto(n-1-j,n-1-i)$. Otherwise it is black. A node can carry both kinds of incident tilings. [THM-643, blue/black line parity](../../../01-canon/theorems/THM-643-blue-black-line-parity-structure.md)

Use the two ordinary self-converse classes represented by the eight-site tiling masks $P=18232$ and $C=56883$. They have respectively 653 and 641 tilings, with exactly 37 blue tilings at each. Assign contiguous bits from zero to the nonconsecutive pairs in lexicographic order. The following masks are *open*. Their complements in 21 bits belong to the indicated closed class.

| States of $x\to y$ | Native line color | All open masks of this color and direction |
|---|---|---|
| $P\to P$ | Blue | 1,428,697 |
| $P\to C$ | Blue | 1,686,931 |
| $C\to P$ | Black | 1,074,957 and 1,205,017 |
| $C\to C$ | Black | 220,435 and 1,619,100 |

For a definite map take the smaller mask when there are two. A path is concatenated at a tournament class by choosing the Hamiltonian presentation for the next outgoing line. The Hamiltonian path may therefore change at an intermediate tournament. A word of transitions with $r$ composite sources has exactly $2^r$ choices of literal directed line sequence within these two states and these colors. Each pair of black choices is exchanged by reflection, so there is just one sequence after folding reflected line pairs. The two states are both self-converse, hence the same construction works on ordinary and converse-merged nodes. Counting literal edges before folding is essential for the $2^r$ claim.

**FINITE-EXACT minimality.** Through seven sites there is no ordered pair of distinct converse-merged classes supporting all four directed transitions with these source colors. At eight there are exactly three, in the canonical masks of the census: $(18232,56883)$, $(25912,56883)$ and $(25912,59001)$. This minimum concerns the two-state representation that supports the *entire* binary transition graph with single directed lines and permits loops. A restricted arithmetic subgraph or an encoding with extra steps poses a different minimum. [Native directed census](../metagraph_directed_triads_20261129/small_census.py)

The image recovers successive prime/composite classifications, but a node does not identify $x$, its magnitude, its valuation, or its arithmetic successor. In fact both chosen nodes have prime ordinary Hamiltonian counts, 653 and 641. Their 37 blue incidences agree. The color is a property of the chosen path presentation. It cannot be recovered by labelling one of these tournaments a blue tournament and the other a black one. A separate intrinsic arithmetic result about *walking* a modulus's first blue gate requires 2 to be a primitive root at that prime in the fixed-sign model. At modulus 7 that traversal fails and at 11 it succeeds. [Arithmetic traversal theorem and hostile primes](../blue_gate_collatz_octant_20261130/README.md)

Run **python3 -B router_check.py** here. The direct part uses only the two given eight-site tournaments. The minimality check imports the full class census and tests each occupied open-to-closed blue pair through order eight. [Independent mask checks](router_check.py)
