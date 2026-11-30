# A compensated binary tree and an infinite paired fork

**FINITE-EXACT.** The existing odd binary-matrix chart can be turned into actual tournaments for all binary addresses of length at most three. Each significant digit costs one new vertex and one reversal between old vertices. The smallest uniform number of prescribed chart arcs one must allow to face backwards is three through the second digit, and four through the third.

**PROVED.** A different construction gives two branches at every height $h_k=25+34\cdot2^k$, together with sevenfold witnesses at the parent and both children for $k\ge3$. At $h_3=297$ the two children are the twin primes 569 and 571. The same construction gives 3983 and 3997. This infinite family has logarithmically many members up to $x$. The general prime coverage and indefinite branching at every board are **OPEN**.

## How many old comparisons need to move?

Use the six-vertex seed $S=(14,60,56,48,33,1)$ in outgoing bit masks. Keep the terminal $w=6$ at a fixed label. At address $d$ use $m=d.\mathrm{bit\_length}()$ bits and one vertex per bit, assigning labels $7,\ldots,6+m$ from most to least significant. Each bit vertex points to the older bit vertices. Give $4$ an arc to every auxiliary vertex, give $w$ an arc to $2$, and give each set-bit vertex an arc to $w$. All other originally unspecified pairs are free. This is the earlier odd chart under a relabelling, with directed Hamiltonian-path count $25+2d$. [Odd binary chart and unavoidable completion paths](../h23_sevenfold_flip_return_20261130/MATRICES.md)

For a complete tournament let the **defect** be the number of prescribed arcs it reverses. Each digit extends a board on its old labels by one new vertex with arbitrary incidences and allows at most one old pair to reverse, including old pairs which had once been free. Leading zeroes at $d=0$ leave the address unchanged. Here is an entire tree. Label $i$ beats $j$ if bit $j$ is set in row $i$. The parent of a positive address $d$ is $\lfloor d/2\rfloor$.

| Address $d$ | Height | Reversed old pair in digit move | Defect | Outgoing masks |
|---:|---:|---|---:|---|
| 0 | 25 | — | 1 | 46,124,56,48,97,0,45 |
| 1 | 27 | 0,4 | 3 | 190,252,184,48,224,0,173,40 |
| 2 | 29 | 0,6 | 3 | 510,508,184,304,480,0,428,40,164 |
| 3 | 31 | 0,6 | 3 | 510,252,184,48,480,0,172,40,238 |
| 4 | 33 | 3,7 | 3 | 1022,1020,184,944,992,0,428,32,164,484 |
| 5 | 35 | 2,8 | 3 | 1022,1020,440,304,992,0,428,40,160,492 |
| 6 | 37 | 3,7 | 4 | 1022,764,184,176,992,0,684,32,750,172 |
| 7 | 39 | 1,8 | 4 | 1022,1020,184,48,992,0,172,40,748,236 |

On the fixed charts at addresses $0,1,2,3$, minimizing defect *separately* gives $1,2,2,2$. With uniform budget two no height-25 board can reach a height-27 board by the specified digit move. With budget three there are 39 distinct labelled height-27 boards reachable from some eligible root. Five can reach 29, six can reach 31, and exactly one can do both. That last board is row $d=1$ above; it has two height-29 choices and only one height-31 choice. The height-31 choice cannot realize both of its children with budget three. The table attains four for the full tree. These minima concern the prescribed ports and the stated one-add, at-most-one-old-flip budget.

The exhaustive check takes every ordered sequence of nonsingleton strong components at the required height, distributes all available singleton vertices in all gaps, and takes all labellings on seven, eight, or nine vertices. Strong cores through order eight suffice since the strong floor at nine is 75. The final depth-three lower bound then tests all orientations of the new incidences and each possible old flip from the forced height-31 board. Direct endpoint subset recursion independently verifies every positive witness. [Complete small-height move quotient](../h23_sevenfold_flip_return_20261130/return23.py) · [THM-1370, strong path-spectrum floor](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)

The **single elementary move** interpretation already fails at 27 at every order, even after singleton positions are forgotten. Four strong-component sequences have height 25 and ten have height 27. Exactly two height-27 sequences are one-move neighbors of some height-25 sequence. Neither has a one-move neighbor of height 29. No height-27 sequence has neighbors at both 29 and 31. The quotient includes the images of all actual adds, deletions and flips; allowing it only enlarges the set of possible continuations.

## The rooted coefficient that survives an unlimited run of spacers

For a tournament $C$ and mark $r$, let $R(C,r)$ count the spanning words in which every consecutive comparison holds except that the step entering $r$ may have either orientation. Equivalently,
$$
R(C,r)=\sum_{P\text{ a simple directed path starting at }r}H(C-V(P)),
\qquad H(\varnothing)=1.
$$
Indeed splitting a spanning word immediately before $r$ leaves a directed prefix and a directed suffix $P$ starting at $r$. In particular $R\ge H(C)$. It can be read off by temporarily allowing both orientations into $r$ when evaluating the coefficient. All witness boards below are complete tournaments.

Put $C$, $k$ singletons and a final singleton $z$ in dominance order. Reverse only $r\to z$. For $k\ge1$ the resulting tournament $B(C,r,k)$ has
$$
H(B(C,r,k))=H(C)+2^k R(C,r).
$$
Every new odd directed cycle uses $z\to r$, a path $P$ from $r$ in $C$, and a subset of the spacers in order. Exactly $2^{k-1}$ subsets give odd length for each $P$, including when $P$ has a single vertex. The remaining spacers have height one, so each new odd cycle has packing weight $2H(C-V(P))$. Two new cycles cannot occur in one packing because they share $z$. The original odd-cycle packing formula gives the displayed identity. Adding one fresh spacer is exactly one vertex move. [Positive-gap formula for physical flips](../h23_three_tournament_moves_20261130/EXTENSIONS.md) · [THM-4876, odd-cycle increments](../../../01-canon/theorems/THM-4876-deletion-and-flip-increments-of-the-hamiltonian-path-count-an-increment-of-two-forces-at-most-three-paths-the-increment-ladder-thm-013-for-all-orders-and-what-extension-spectra-forbid-for-chan-pak.md)

| Board | $H$ | $R$ | $r$ | Outgoing masks |
|---|---:|---:|---:|---|
| $A$ | 25 | 34 | 4 | 38,60,56,17,33,8 |
| $B$ | 27 | 34 | 4 | 2,60,57,17,33,9 |
| $E$ | 175 | 952 | 0 | 246,172,120,241,226,192,130,4 |
| $F$ | 189 | 476 | 0 | 240,41,123,241,98,64,130,54 |
| $D$ | 29 | 34 | 6 | 118,124,88,113,96,4,32 |
| $J$ | 203 | 476 | 5 | 222,236,152,240,98,197,132,16 |
| $L$ | 31 | 34 | 5 | 46,20,56,50,33,2 |

Take $k\ge3$. The board from $A$ with $k$ spacers realizes $h_k$ and the board from $E$ with $k-2$ spacers realizes $7h_k$, since $952=4\cdot7\cdot34$. The left children add one spacer on both boards. For the right child add one spacer and flip the two core pairs $\{0,2\},\{0,5\}$ to change $A$ to $B$. It has height $27+34\cdot2^{k+1}=2h_k-23$. In the companion, add two spacers and change $E$ to $F$ by flipping $\{0,1\},\{0,2\},\{1,2\},\{1,7\},\{4,7\},\{5,7\}$. Its height is $189+476\cdot2^k=7(2h_k-23)$. The labelled mark and all inherited comparisons outside the retuned core survive. These are finite move counts independent of $k$.

The two heights on the $B$ branch also have explicit children: from $h=27+34\cdot2^k$ their values are $29+34\cdot2^{k+1}$ and $31+34\cdot2^{k+1}$, covered by $D$ and $L$. The $D$ values have sevenfold partners via $J$. A fixed bijection of the marked cores, after adding a source if needed, lets one retune between these bounded boards by finitely many flips. The source goes before the entire old tournament, including the spacers and terminal. This realizes the seven-vertex core consisting of the source followed by the original six vertices without changing height or rooted response. The second right branch meets an exact obstruction for the 217-based flip construction below.

A cheaper fork illustrates why slope matching must keep its arithmetic. Mark $0$ in $(2,8,3,37,15,87,31)$ and reverse $\{3,4\}$. The two cores have heights 25 and 27 and identical $R=30$. Hence one add, optionally followed by **one** inherited flip, supplies the two digit children all along $25+30\cdot2^k$. Every height on the 25 rail is divisible by five and every height on the 27 rail by three. The $R=34$ rail supplies prime examples because it avoids these forced factors. Infinitely many primes on either rail would be a separate assertion.

## Exactly one exceptional exponent on the second right branch

**FINITE-EXACT with all-order consequence.** A single flip from *some* tournament of height 217 can reach $7(31+34\cdot2^k)$ for $k\ge1$ exactly when $k=1$. The exceptional target is 693. In particular the prime 167 at $k=2$ has no 1169 witness from a height-217 board by one flip. This statement concerns a specific route to 1169.

Since $217=7\cdot31$ and height 7 is impossible, any height-217 tournament has one nonsingleton strong component $C$. Its order is at most ten because the strong floor at eleven is 225. A flip in $C$ has a fixed output independent of exterior singletons. A flip between components with at least one intermediate singleton has increment $c2^m$, $m\ge1$. If $C$ is outside the interval then $c=217$. If an endpoint lies in $C$ the coefficient is a rooted response of $C$ or its converse. If $C$ lies strictly inside it is $\sum_{U\subseteq V(C)}H(C[U])H(C[V(C)\setminus U])$. This is the number of words cut by a fresh bidirectional vertex. None of these coefficients has odd part 119, the odd part of $7\cdot34$. The remaining positions, with zero intermediate singletons or with an internal flip, yield exactly one exponent on the target progression.

The [exhaustive gap check](gap217.cpp) tests all strong classes through order nine. There are 22 of height 217 on eight vertices and 19 on nine. For order ten it extends the 726 strong nine-vertex classes of height at most 217 in every nonconstant orientation and finds 22 qualifying insertions before deduplication. Every strong ten-vertex board has a strong nine-vertex deletion, and addition is height-monotone. For each qualifying board it tests every mark, an exterior bidirectional mark, internal flips, and all zero-gap endpoint placements. The finite exponent $k=1$ is the positive control. [THM-1370, strong deletion and insertion bounds](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [THM-4744, low-height class census](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md)

Run `python3 -B children.py --audit` in this directory for both the full small search and the port witnesses. The optional census requires nauty's `gentourng` and a C++17 compiler. The default `python3 -B children.py` checks every displayed witness with standard Python. [Checker](children.py) · [Labelled chart census](chart_audit.cpp)
