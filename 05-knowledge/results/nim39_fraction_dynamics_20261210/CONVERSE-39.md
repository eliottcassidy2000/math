# Why forgetting path direction hides the loss at spacing seven

**PROVED.** The first nontransitive quotient for the 61 rotations has a nine-vertex core. Its 39 Hamiltonian path classes can index the 39 independent binary line readings on the board. In this indexing, precisely **two** equations hold at spacing seven. One joins the six- and nine-run classes. The other joins the five-, six- and seven-run classes. After folding the classes by converse the dimension is **25** at both spacings seven and eight. Thus keeping the direction of the path matters even to detecting the rank drop.

The two ingredients are the [path-orbit prefix code](CHANPAK-SIXTY-ONE.md#5-the-prefix-weights-inside-the-117) and the [line incidence basis](KNIGHT-RANK-SEVEN.md#a-physical-basis-for-the-marked-39). The following identifies the actual objects counted, beyond equality of totals.

## Coordinate map

Use $C_3[C_3,C_3,C_3]$ with the indicated cyclic orientations and quotient by the internal rotations and cyclic rotation of the blocks. Write $P(k,b)$ for the bit assigned to the path class with $k$ runs and binary word of value $b$, most significant bit first. A two-visit bit is first run length minus one. A three-visit bit is zero for positive orientation. For up to six runs read blocks in starting order, thereafter in reverse order, omitting blocks with only one visit. In the long cases the two-visit bits precede the three-visit bits. This fixes the gauge.

| Runs $k$ | Classes | Reading for class $b$ |
|---:|---:|---|
| 3, 4, 5 | 1, 2, 4 | left-child column sum of prefix $b$ of length $k-3$ |
| 6 | 8 | row $b$ |
| 7, 8, 9 | 8 each | individual diagonal for leaf $b$ and width $2^{k-6}$ in the incidence table |

The columns of the first type and the rows recover all 15 independent margins. The specified diagonal choices add the 24 proper prefix–leaf incidences. This accounts for $8(1)+4(3)+2(5)+1(9)$. Other choices of axes or bit conventions may relabel the equations.

**Generality of the path side.** Replace three blocks by $h\ge3$ cyclic triples in a tournament whose quotient has a designated Hamiltonian cycle. Admit only paths whose next block at each change follows that cycle. Normalize the starting block and rotate each inner triple. For $k=h+\ell$, $0\le\ell<h$, exactly $\ell$ blocks have two visits, giving $2^\ell$ classes. For $k=2h,\ldots,3h$ every block has two or three visits, giving $2^h$ classes at each length. The paired lengths $h+\ell$ and $3h-\ell$ again encode a node and its incidences with all descendant leaves. Hence the total is $(h+2)2^h-1$. Normalizing the start is a symmetry of this restricted language. For an arbitrary quotient it need not extend to an automorphism of the tournament. At $h=3$ the run constraint is automatic. The ordinary line rank at side $2^h$ matches this count for $h=3$ but is smaller at every $h\ge4$.

## Directions and the two checks

At spacing seven the two corner identities in the line theorem read
$$
 P(9,0)=P(6,6),\qquad
 P(7,0)=P(5,0)+\sum_{i=0}^{6}P(6,i).
$$
The sum is XOR. They are independent, and line rank 37 proves completeness. Thus a single missing reading can be recovered from the others at exactly ten of the 39 addresses. **Exactly 17 unordered pairs** of missing readings can be recovered. The two equation supports have sizes 2 and 9, meeting just at $P(6,6)$. Their nonzero two-bit column types occur $1,8,1$ times. Two erased positions are recoverable precisely for distinct nonzero columns, giving $8+1+8$. These are statements on the linear board space, or for affine decoders on the [actual prime bands spanning it](PRIME-BOARD-SPAN.md).

Reverse the path and negate both cyclic labels. This is an involution on path orbits since it conjugates rotations to rotations. The order of the visits reverses. Each two-visit bit complements, and a three-visit bit is preserved since its orientation reverses twice. With the start normalized again, the numbers fixed for $k=3,\ldots,9$ are
$$
 1,\ 0,\ 2,\ 0,\ 4,\ 0,\ 4 .
$$
For instance at six runs the binary word reverses and complements. At nine runs it only reverses. In total there are eleven fixed classes and fourteen pairs.

Keep each fixed bit and XOR each exchanged pair. This specifies the 25-dimensional **linear** converse observation on the free 39 coordinates. Any relation on it at spacing seven would give a converse-invariant check in the span of the two displayed equations. But the first check contains $P(6,6)$ which goes to $P(6,4)$, the second has $P(7,0)$ which goes to $P(7,6)$, and the sum still has the unpaired seven-run term. None works. So the two losses are invisible to the folded observer. This does not assert a geometric reflection of the physical board.

**FINITE-EXACT.** Run **python3 -B converse_39.py** in this directory. The [checker](converse_39.py) uses all 3,159 paths in the [tournament computation](chanpak_sixty_one.py) and the actual [line probes](knight_rank_seven.py). For spacings one through eight, the marked ranks are $15,22,29,32,39,39,37,39$ and the folded ranks are $15,22,25,25,25,25,25,25$. It also checks all two-erasure patterns.
