# Which last digit did the construction retain?

The [March digit trick](../../../04-computation/keys_to_universe.py) adjoins one binary choice to a leading digit. The [July conditional collision test](../../../01-canon/theorems/THM-2519-last-digit-collision-drift-and-k13-dirichlet-boundary.md) (THM-2519) distinguishes knowing a distribution from knowing a predecessor. The [November Chan–Pak calculation](../chanpak_decimal_kernel_20261122/DECIMAL.md) shows how a second decimal branch can fold. Here is a common test for the four current placements. The variables to hold fixed are as important as the target.

Take $u_d=1,3,19,37$ for $d=0,1,2,3$. They end in $3^d\bmod10$. For a word let $P$ be the product of its labels. In a **one-letter** test, name the missing site and hold every other letter fixed. Dividing the last digit of $P$ by the known endings recovers $d$. But the induced four-element law is cyclic. The relative sheet law is XOR. For example, the two first moves in $3\cdot3$ cancel as sheet changes and give 9 as an ending. The [explicit prefix involution](DECIMAL-SHEETS.md#the-same-distribution-with-an-explicit-inverse-at-every-prefix) translates the two laws. The [merge theorem](DECIMAL-MERGES.md) tells exactly when the translation can be omitted.

## Classifying the repair for any function of the ending

**PROVED.** Let the observed report depend only on the ending, with values $f_i$ on $3^i\bmod10$ in cyclic order. This includes the units digit of every integer polynomial. A context with exponent $t$ gives $f_{t+d}$, with indices modulo four. Compare two ways to recover the missing letter in **every** context.

* A fixed tag is an extra function of the letter, independent of the context. The decoder knows the context. This tag can also be taken from a whole-word XOR when the tag is a linear bit of the two-bit label.
* A return reads the **same function** after multiplying the input by a fixed power of 3. The table counts total readings, including the first. Returns alone can fail even with every such reading.

| Equal-value classes of $f$ in cyclic order | Least tag alphabet | Least readings with returns alone |
|---|---:|---:|
| All distinct | 1 | 1 |
| One equal adjacent pair, other two distinct | 2 | 2 |
| One equal opposite pair, other two distinct | 2 | 2 |
| Two equal pairs, each adjacent | 2 | 2 |
| Two equal pairs, each opposite | 2 | Impossible |
| Three equal, one different | 4 | 3 |
| Constant | 4 | Impossible |

For tags, join two letters when some context confuses them. An adjacent equality generates a four-cycle by translation. An opposite equality generates the two diagonals. Both together generate $K_4$. Optimal tags are the low bit $x$ for the cycle and the high bit $y$ for the diagonals. For returns, test $f_i,f_{i+1}$. These four ordered pairs are distinct in each of the three rows with cost two. In the three-equal case two readings can isolate at most two letters, and three consecutive readings suffice. The two impossible rows have period dividing two. Run **python3 -B decimal_merges.py** for all $4^4$ labelled output tables, which cover every partition.

The examples differ sharply. Cubing permutes the four endings. Squaring identifies opposite letters and no multiplicative return can separate them. The high sheet bit works. The triangular reading $x(2x-1)$ has a single adjacent equality, so its repair is the **other** sheet bit. The [precise pole and precision calculation](DECIMAL-POLES.md) explains why multiplying by four also gives a return for that polynomial, even at higher precision. The fourth power of $x-1$ gives the three-equal case.

## Changing the unknown changes the answer

| Unknown | Fixed data | What recovers it |
|---|---|---|
| One placement | All other named placements | One product digit. For the triangular read add one relative bit or one return. |
| Sheet signs | Product of the original labels | Modulo 20 recovers the two relative signs, modulo 40 all three absolute signs. [Character table and carries](DECIMAL-SHEETS.md) |
| Histogram of twelve placements | Fixed product, no positions | Five digits. Four leave just two histograms at 0321. One named low bit resolves that pair. [Proof](DECIMAL-SHEETS.md#exactly-one-four-place-collision-by-hand) |
| Same histogram from physical intersections | Oriented endpoint bits | Two signed decimal digits and one comparison. The best adaptive two-query scheme needs the comparison on only 30,826 of $4^{12}$ words. [Optimal query calculation](../../../research/eight-plane-ferrers-decimal-two-digits.md) |
| Ordered twelve-letter word | Designed products retaining the same labels modulo 40 | Eight digits with memory inside two adjacent pairs. The order is absent from the original product. [Capacity theorem and decoder](DECIMAL-ORDER.md) |
| Guarded Fibonacci word on twelve sites | Units digits of both widths | Either tens digit finishes the word. With both widths modulo $10^r$ and all endpoint bits, the first possible **carry** ambiguity occurs at exactly $2\lceil\log_\phi(10^r)\rceil-2$ sites. [All-precision proof by finite closure](DECIMAL-RETURN.md) |
| Three guarded carries | Both units digits plus endpoint bits | Six symbols are optimal. Without the endpoint bits a single signed intersection modulo nine works, and every such reading modulo ten fails. [377-word calculation](../../../research/ferrers-decimal-width-fixed-sidecar.md) |
| Missing deck sign in a tournament join | Hamiltonian path counts of four six-vertex blocks | Odd cycles and intersecting pairs supply it. Giving individual paths equal weight changes the distribution of placements. [Tournament proof and sharp error](DECIMAL-JOINS.md) |
| Common translation of three interior prime labels | Gap candidates, starting residue | A single-site inverse can miss this direction. The weights $1,5,5$ keep the mod-40 report and see the first changed digit. [Actual heights 2 and 42](GILBREATH-DECIMAL-PRODUCT.md) |

The splitting-line statements refer to [named deformation choices](../../../research/eight-plane-ferrers-node-count-parity-and-line-bank-index.md). The digit products encode those choices. They do not count distinct curves on a pinned surface. The binary graph corrections, guarded widths and prime windows each have their own input space.
