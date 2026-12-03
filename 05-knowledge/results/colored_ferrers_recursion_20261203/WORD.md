# A color-directed cursor for the Fibonacci Ferrers staircase

**PROVED for the canonical shared dictionary.** Read a row from its right edge into its interior. The infinite word starts `CABCACABCABCACABC`, as in the supplied prefix. Keep the ordered exceptional rows $A,0,B,C$ of areas $1,0,1,1$. The zero has no cell and its slot separates $A$ and $B$. Ordinary rows start with the $C$ row. We use $F_1=F_2=1$, and the ordinary Zeckendorf blocks have indices $i\ge2$. A physical row read from left to right is the reverse of its stripe prefix. Reflection preserves all block lengths and incidences in the description below.

The earlier canonical dictionary is $C\mapsto CA$, $A\mapsto B$, $B\mapsto CA$. Pair $CA$ into one long tile $U$ and leave $B$ as the short tile $V$. At larger scales the rule is $U\mapsto UV$, $V\mapsto U$. This choice expands a Fibonacci value by its lexicographically largest proper nonconsecutive marked support; the binary tile rule is the compressed recursion and its two immediate children need not themselves be nonconsecutive Fibonacci terms. Retaining the zero permits another legal support already at area two, $A+B$. The supplied finite prefix agrees with the canonical rule. The older differing letter at 35 requires an occurrence-dependent choice. [Canonical proper expansions](../session41_owned_attachments_fibonacci_20261023/fibonacci/RESULTS.md) · [Shared-dictionary classification](../zeckendorf_target_selection_20261113/history/SHARED_DICTIONARY.md) · [Factor complexity and rotation](../ferrers_zeckendorf_stripe_lanes_20261203/README.md)

## Reading the physical cuts without an integer argument

Draw a cursor immediately before the next cell of the infinite stripe. The cells preceding it form the row of area $n$, starting with the empty row $n=0$. First group every $CA$ and every $B$. At the next scale pair every $V$ with its immediate left $U$ into $UV$ and group each remaining $U$ singly. The predecessors of distinct $V$ are distinct. Every $V$ has such a predecessor, and each factor $UV$ has a single possible parent $U$. This recovers the canonical infinite tiling level by level, including its left boundary. The desubstitution uses the neighboring color when necessary; a finite fragment cut out of context can end partway through a tile.

If the next cell is $A$, take its left sibling $C$ as the first block. Ascend to the tile containing the next cell. Whenever this tile is $V$, take its left sibling $U$ as a whole block, and ascend again. At all other visits simply ascend. Stop when the containing tile begins at the left boundary; equivalently, continue with zero digits thereafter. For a finite diagram a containing prefix tile that extends past the cursor provides the required context.

At level $r\ge0$, the physical lengths of $U,V$ are $F_{r+3},F_{r+2}$. Write $d_2=1$ for the first $C$ sibling and $d_{r+3}=1$ for a selected $U$ at level $r$. Every frame taken is the left sibling of the branch carrying the next cell. These disjoint siblings cover the preceding prefix: the initial supertile eventually covers the entire prefix-and-cursor, and the prefix before its distinguished child is exactly the union of the earlier siblings. A marked $V$ has parent $U$, so the next digit is zero. If the initial $A$ is marked its parent is also $U$. Thus no adjacent digits are one, and the descending list of the siblings is precisely the Zeckendorf cut of the physical row. Conversely, their total length recovers the address. The algorithm branches on colors and parent pointers throughout.

A memoized generator needs only the three terminal letters and the two colored tile types at each depth. Indeed each $V$ above the first scale is a pointer to the previous $U$, and each new $U$ takes one concatenation. Through $r$ rounds of the three-letter substitution there are exactly $r$ distinct required nonterminal outputs $\sigma(C),\ldots,\sigma^r(C)$, of Fibonacci lengths $2,3,5,\ldots$. A binary concatenation dictionary returning them all needs at least $r$ nonterminal nodes and the construction attains that bound. A cache indexed by raw color alone already identifies the unequal outputs $C$ and $CA$ at depths zero and one. The parent context or the depth of the call is the required extra data.

## The new cell calls one of three update rules

Maintain the stack of physically contiguous Zeckendorf blocks with its smallest block at the update end. Let $r$ count how many existing blocks enter the one new end block when the next cell is attached.

| Incoming color | Old blocks consumed | New end block |
|---|---|---|
| $C$ | none | $F_2$ |
| $A$ | the maximal chain $F_2,F_4,\ldots,F_{2r}$ | $F_{2r+1}$ |
| $B$ | the maximal chain $F_3,F_5,\ldots,F_{2r+1}$ | $F_{2r+2}$ |

The sibling rule reads $d_2=1$ immediately before an $A$; immediately before a $B$ it reads $d_2=0,d_3=1$, and before $C$ it reads two zeros. In each active case the displayed sums with the incoming unit telescope to the given new block. Maximality of the alternating chain and the old nonconsecutivity leave a legal cut adjoining the unaffected larger blocks. It is the same colored cell string, since both cuts are prefixes of the same substitution tiling. The cursor rule recognizes actual siblings, and a stack implementation can equivalently test pointers to the next expected scale. A letter picks the branch but cannot by itself specify the work: steps $1\to2$ and $4\to5$ both call $A$ and consume one and two old blocks respectively.

Exactly $H-s_Z(H)$ old blocks have been consumed after the first $H$ updates from the empty row, where $s_Z(H)$ is the number of parts in its final Zeckendorf representation. Every update creates one block and the stack-size changes telescope. Since $s_Z(H)=O(\log(H+1))$, maintaining the cuts costs amortized constant time per row in a pointer model, counting each push, pop and final unsuccessful sibling test at unit cost. Materializing every individual cell of all $H$ rows still has triangular output size.

## Exact addresses of a color ancestry pattern

Fix any legal string $w=(d_2,\ldots,d_{k+1})$ of $k\ge1$ low ancestry digits and write $b=\sum_{i=2}^{k+1}d_iF_i$, $t=d_{k+1}$ and $s=k+t$. Its addresses in increasing order are exactly
$$
 n_m=b+F_{s+1}m+F_s\lfloor (m+1)/\phi\rfloor,\qquad m=0,1,2,\ldots .
$$
In fact its arbitrary suffix starts at index $k+2+t$. Shifting every ordinary Zeckendorf index up by $s$ supplies all such suffixes. For $m=\sum e_i F_i$, the error $\sum e_i F_{i+1}-\phi m=\sum e_i(-1/\phi)^i$ lies strictly between $-\phi^{-2}$ and $\phi^{-1}$ by the two geometric tails. Hence $\sum e_i F_{i+1}=m+\lfloor(m+1)/\phi\rfloor$. The Fibonacci addition law at shift $s$ now gives the formula. It is strictly increasing. Both gap sizes $F_{s+1},F_{s+2}$ occur, by irrationality; the first gap uses the larger size. The density is $\phi^{-s}$ since $F_{s+1}+F_s/\phi=\phi^s$.

In particular for an address sampled by natural density the successive upward digits form a Markov chain started at $d_1=0$, with $P(1\mid0)=\phi^{-2}$, $P(0\mid0)=\phi^{-1}$ and $P(0\mid1)=1$. This follows by taking ratios of the cylinder densities. For nonempty marked depths $2\le j_1<\cdots<j_h$, the probability that all their blocks occur in the same row is
$$
 \frac{F_{j_1-1}}{\phi^{j_h}}\prod_{i=2}^{h} F_{j_i-j_{i-1}-1}.
$$
Indeed there are $F_{j_1-1}$ legal lower paths with last digit one, then $F_{j_i-j_{i-1}-1}$ continuations returning from one to one over each such gap; each completed path has mass $\phi^{-j_h}$. Adjacent marks have zero weight. Inclusion–exclusion on additional forbidden depths gives any specified mixture of required and forbidden blocks.

The two active colors have the same conditional law of update lengths. The density of an $A$ step with $r\ge j$ is $\phi^{-2j}$ from the fixed alternating low digits ending at index $2j$. For a $B$ step it is $\phi^{-(2j+1)}$. Thus, conditional on either active letter, $\Pr(r\ge j)=\phi^{-2(j-1)}$ for $j\ge1$. Unconditionally $\Pr(r=0)=\phi^{-2}$ and $\Pr(r=j)=\phi^{-2j}$ for $j\ge1$. Arbitrarily deep reassemblies occur, with mean one consumed block.

Finally there are $F_k$ legal digit cylinders of length $k$ ending in one. The entropy of $k$ upward digits at a random address is therefore exactly
$$
 H_k=\left(k+F_k\phi^{-(k+1)}\right)\log\phi.
$$
The entropy rate along the ancestry is $\log\phi$. Reading $k$ consecutive physical colors along a row has entropy at most $\log(k+2)$ by the inherited exact factor count, hence rate zero. The contrast is between two specified observations of the same colored structure. This is independent of permutations or orientations of a tournament.

**FINITE-EXACT replay.** Run `python3 word_check.py` here. It builds a colored tree without numerical arguments to the cursor, checks its recovered cuts against standard greedy Zeckendorf, checks every update through 6764, and independently compares the address and carry formulae with finite counts. All density statements above follow from the infinite proof.
