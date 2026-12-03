# Ferrers paths for Pollock's two conjectures

Put $T_i=\binom{i+2}{3}$ and $O_i=(2i^3+i)/3$ for $i\ge0$. A diagram at height $n$ is a partition of $n$ with positive row lengths in the chosen sequence. Its height here means its total number of cells. Zero summands may pad a fixed number of slots. A step keeps a row if some positive row length occurs in both diagrams. Moving, splitting or merging the other rows is allowed.

**FINITE-EXACT from the repository's certified intervals.** There is a single path of five-slot tetrahedral diagrams from 1 through **61,059,882,188,714,091** on which every step keeps a positive row. For seven-slot octahedral diagrams there are two such paths, from 1 to 79 and from 80 through **33,009,389,964,379,308,197,460,551,297,024,665,374**. Crossing from 79 to 80 forces a complete rewrite. At both upper endpoints the proof also extends the previously certified interval of representable integers. [Five-row path](SHELLS.md) · [Seven-row paths](OGLUE.md)

**OPEN.** Pollock's predictions of five tetrahedral and seven octahedral summands for every integer remain open. No integer is known to require eight octahedral terms. The repository's unconditioned eight-term result supplies input diagrams to compress. Brady proves the large-number seven-term theorem; the repository includes further explicit lower and upper ranges. [Eight-term theorem](../pollock_dual_solids_eight_bridge_20261203/README.md) · [Explicit seven-term ranges](../pollock_trillion_seed_small_form_20261203/README.md) · [Brady](https://arxiv.org/abs/1509.04316) · [Ponomarenko on tetrahedral sums](https://vadim.sdsu.edu/maa-pollock-v3.pdf)

## When can an existing row survive?

**PROVED.** Let $A$ be a set of nonnegative integers containing zero. For an input partition of $n$ into $k\ge2$ positive elements $a_i$ of $A$, a specified row $a_i$ can survive in a diagram of $n+\delta$ with at most $h$ rows exactly when $n+\delta-a_i\in(h-1)A$. Here $rA$ is the sumset with $r$ slots, padded by zero. Remove the row for necessity and append it for sufficiency. This yields an edit algorithm: test residuals, solve one successful residual by bounded enumeration, and put its row back.

Suppose the holes of $(h-1)A$ in $[0,L]$ are $E$ with maximum $C$. For $\delta\in\{0,1\}$ and $n+\delta\le L$, an input blocks every row precisely if $n+\delta-a_i\in E$ for all $i$. Summing gives
$$
 (k-1)n+k\delta\ \le\ kC.
$$
This compresses the search. Try only $n=e+a-\delta$ below that bound; at each trial enumerate partitions using exactly $k$ elements of $A\cap(n+\delta-E)$. Inputs with fewer rows can be padded, but a padding zero cannot count as a surviving row. For a same-budget successor with a spare slot one can just append a unit.

The inherited four-tetrahedral interval ends at $L_T=256{,}000{,}000{,}000$ with 241 holes, maximum 343867. The five-octahedral interval ends at $L_5=235{,}680{,}479{,}880{,}128{,}444$ with 180 holes, maximum 11579. The six-octahedral interval ends at $L_6=26{,}968{,}026{,}561{,}990{,}563{,}371{,}501{,}905$ with twelve holes, maximum 309. Of the 180 known five-term holes, 168 require six terms and twelve require seven. The intervals above are the certified domains used here. [Tetrahedral certificate](../pollock_dual_solids_eight_bridge_20261203/README.md) · [Octahedral certificate](../pollock_trillion_seed_small_form_20261203/README.md)

| Input and target | Target height cutoff | Positive input diagrams blocking every original row | Distinct input heights |
|---|---:|---:|---:|
| Tetrahedral, five to five, add one | $L_T$ | 11 | 11 |
| Tetrahedral, six to five, same height | $L_T$ | 4 | 4 |
| Octahedral, seven to seven, add one | $L_6$ | 1 | 1 |
| Octahedral, eight to seven, same height | $L_6$ | 1 | 1 |
| Octahedral, six to six, add one | $L_5$ | 23 | 18 |
| Octahedral, seven to six, same height | $L_5$ | 46 | 32 |

The eleven tetrahedral inputs occur at 20, 36, 107, 271, 662, 1156, 1612, 2040, 2056, 2612 and 2742. For example five rows of length 4 give 20. Keeping a 4 at 21 would require 17 in four tetrahedral rows, which is impossible. Yet the diagram consisting of one row of length 20 can append a 1. The checker prints all eleven diagrams and the four blocked six-row inputs. Each of the latter can be completely rewritten using the existing five-term coverage.

At 79 the only seven-slot octahedral diagram is $4\cdot19+3\cdot1$. At 80 the only one is $44+6\cdot6$. These supports are disjoint. At 80 the eight-row input $4\cdot19+4\cdot1$ also shares no row with the seven-row answer. Every other eight-positive-row input in the six-term certified interval admits a seven-slot replacement keeping at least one positive row. The displayed complete replacement solves the last case at 80. Any as-yet unknown eight-only integer must therefore lie outside the known seven-term prefix, and every row of any eight-term input would have a residual missing from $6O$. At large height at most one residual can be at most 309, since any two residuals have sum at least $n$. At least seven positions would have to point to holes above $L_6$; these holes may repeat.

![Ferrers row lengths at the forced octahedral step and at a tetrahedral branching choice](row_moves.svg)

## Following a single path

In the five-slot tetrahedral fiber start at the single positive row at 1. At each next height retain the diagrams sharing a two-element submultiset with a previously reachable diagram, requiring that this submultiset contain a positive row. The second common element can be a padding zero. Exact enumeration reaches 2743, so backward choice of predecessors gives a single path using at most three slot replacements throughout this prefix. Requiring three common slots and a positive shared row first fails at target 6. From 2743 onward through $L_T$ every positive diagram can advance while keeping a positive row, by the obstruction classification. This extends the same path, now with at most four replaced slots. The algorithm stores only the current reachable layer. [Finite replay](moves_check.py)

To go farther, hold a large row of length $u$ while the remaining four or six rows run over a certified interval of residual heights. Let $v$ be the next large row. To switch anchors use a third positive row $t$ and write $v-u-1=A-B$, where each of $A,B$ costs at most three tetrahedral or five octahedral rows. At consecutive heights use the layouts $u+t+A$ and $v+t+B$. They keep $t$, and the layouts immediately outside them keep $u$ or $v$. Bounding $B$ keeps successive transition heights in order. The main common rows are $t=349504$ for tetrahedra and $t=344$ for octahedra. One additional tetrahedral change of anchor uses the row 171700; its final isolated four-term hole is crossed by keeping 3654 for three consecutive heights. This extends five-term coverage by 256,000,000,001 integers and seven-term coverage by $L_6+1$ integers over the cited prefixes. [Tetrahedral construction](SHELLS.md) · [Octahedral construction](OGLUE.md)

A global sufficient condition follows from the row test. If the 241 known four-tetrahedral holes are the entire complement of $4T$, then the eleven blocked diagrams above are the entire obstruction list and the finite five-row path continues indefinitely. If the twelve known six-octahedral holes are the entire complement of $6O$, the two seven-row paths extend with exactly the one forced break. Both assumptions concern thinner sumsets than Pollock's conjectures and remain open.

The geometry has a simple topological model. At one height take a simplex on the diagrams containing each specified positive row length, then take the union of these simplices. Every nonempty intersection is itself a simplex. By the finite nerve theorem this union has the homotopy type of the complex whose faces are sets of distinct row lengths that fit together in a single diagram. Heights can be glued along diagrams' common row labels. The unique seven-slot diagrams at 79 and 80 share no label at all. Multiplicities disappear in this model; the two-slot reachability test above retains them explicitly. At octahedral height 417, the boundary of a tetrahedron on row sizes 1, 19, 85 and 231 is a retract of the seven-slot support complex. Its triangles occur in valid decompositions, but no collection of three-dimensional faces fills this sphere. At 3507 a retract carries a three-dimensional sphere. These are finite homology witnesses at fixed height. [Support topology of all 180 exceptions](TOPOLOGY.md)

**A loop formed by one unit step.** Let $K_n$ denote the row-support complex just defined. A face in $K_n\cap K_{n+1}$ records distinct row lengths that can survive together across the step. For five tetrahedral rows, the maximal faces of $K_{23}$ are $\{1,4,10\}$ and $\{1,20\}$. The maximal faces of $K_{24}$ are the three edges $\{1,20\},\{4,10\},\{4,20\}$. Each complex contracts to a point. Their intersection consists of the two disjoint edges $\{1,20\}$ and $\{4,10\}$. After identifying equal row sizes, their union retracts onto the loop $1,4,20,1$. Explicitly, collapse the filled triangle on $1,4,10$ across its free edge $1,10$, then delete the leaf 10. Thus allowing a choice between two successive heights creates a loop that exists at neither height alone. Seven octahedral rows exhibit the same phenomenon at 111 and 112. [Exact face lists and homology replay](topology_check.py)

## Transferring the 180 octahedral exceptions

For an octahedral index $i$, define $F(i)=(i^3-i)/6$, so $O_i=4F(i)+i$. Seven indices of sum $S$ give a tetrahedral total $M=(n-S)/4$. Indices 0 and 1 contribute no projected tetrahedral row. There exists a seven-slot decomposition of $n$ projecting directly to at most five positive tetrahedral rows exactly when $n-j\in5O$ for some $j=0,1,2$. Indeed one can peel off two zero-or-unit slots, and conversely restore them to a five-slot representation. [Dual solids identity](../pollock_dual_solids_eight_bridge_20261203/README.md)

Through $L_5$ the only failures are the endpoints of three consecutive five-term holes, namely 36, 74, 80, 207 and 876. In each case the projected diagram admits a short rewrite preserving its tetrahedral area. The checker gives the octahedral indices for each row below.

| Octahedral height | Positive projected tetrahedral rows | Same area after editing |
|---:|---|---|
| 36 | six 1s | $4+1+1$ |
| 74 | $10+5\cdot1$ | $10+4+1$ |
| 80 | $10+6\cdot1$ | $10+4+1+1$ |
| 207 | $4\cdot10+4+1+1$ | $20+20+4+1+1$ |
| 876 | $120+84+4+4\cdot1$ | $120+84+4+4$ |

Thus every octahedral height through this cutoff has a seven-slot witness whose projected area admits a five-row tetrahedral diagram, with an extra edit needed at just five heights. Covering all *prescribed tetrahedral heights* by projection would require separate control of $S$. In fact simultaneous unit increments force $S$ to fall by three at each step, so they cannot persist indefinitely on consecutive octahedral heights. Infinite isolated simultaneous edits do exist. [Pell construction and its sharp curvature bound](DIAGONAL.md)

## Other proof mechanisms

- For every one of the twelve seven-term residuals $e$, there are infinitely many eight-term inputs $O_a+e$ repaired using $O_{a-1}$ and six smaller terms. The count of anchors in $[X,2X)$ has order $X/\log X$ within the specified three-pair common-prime construction. [Octahedral proof](OCTA.md)
- Two-row tetrahedral edits of index radius two admit an exact quadratic-norm criterion. Radius three is necessary and sufficient for persistent gap seven. A gap-five edit plus three filler rows produces intervals of 32 consecutive five-term heights at arbitrarily large scales. [Tetrahedral proof](TETRA.md)
- The polygonal axis holds geometric dimension at two and varies the number of sides $s$; Fermat's theorem gives at most $s$ polygonal numbers, and $2s-1$ attains that budget for every $s\ge3$. The simplex axis uses $\binom{i+d-1}{d}$ and raises $d$. There is a constructive uniform upper bound $O(d\,4^d\log(d+1))$ and a lower bound of order $d\log\log d$ along a sequence of dimensions. The exact uniform budget is 1 in dimension one and 3 in dimension two. In dimension three the target is five, and 17 already needs five tetrahedral rows. Higher-dimensional budgets cannot obey a fixed $d+2$ law. [Simplex proof](SIMPLEX.md) · [Mixed-radix, residue and cubical moves](../pollock_simplex_axis_20261203/README.md) · [Polygonal number theorem, Nathanson](https://www.theoryofnumbers.com/melnathanson/pdfs/nath1987-55.pdf)

Run the Python checkers linked in each section with Python 3. The wide intervals used for the retention classification are inherited from the two linked certificates. The new finite work uses the small hole sets, enumerates all candidate blocked inputs and connects the small successive fibers. Each companion note states its independent proof or reproduction command.
