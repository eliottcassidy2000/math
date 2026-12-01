# A 125-vertex tournament address book, and which Moore contacts it cannot merge

**PROVED and FINITE-EXACT**, December 1, 2026. The tournament and its incidence decoders are explicit. The obstructions are for stated encoding grammars; no degree-57 Moore graph or proof of nonexistence is claimed.

## The two ways to read 125

The small graphs really do give the crossing-degree ladder **1, 5, 25**: the Petersen and Hoffman–Singleton crossing blocks are the first two affine incidence boards, and an equitable equal split of a degree-57 graph would have internal/crossing degrees 32/25 because its balanced sign vector has eigenvalue 7. Such a split, preserved by a semiregular order-13 automorphism, has 125 orbit labels in each half. This is a different claim from **125 equitable cells of size 26** on all 3,250 sites. [Hafner's construction](https://doi.org/10.37236/1830) · [Earlier fifth-power halves](../moore_fixed_order_spectra_20261124/FIFTH-POWER-HALVES.md) · [Affine panels and their 24-dimensional kernel](../moore_125_affine_panels_and_nemenyi_inverse_20261127/README.md).

Here is a literal unmarked **125-vertex tournament** that reads both copies of the 125 labels. Take the cyclic tournament $i\to j$ for $j-i\in\{1,2\}$ in $\mathbb F_5$, reverse $0\to1$, and call the result $R$. Take its threefold lexicographic power $R[R[R]]$: the first differing digit decides the arrow. The five scores in $R$ are $(1,3,2,2,2)$ and the three tied vertices have respectively distinct incidence patterns toward $0,1$. Thus every digit is identifiable. The seed is strong and prime (the replay tests all proper subsets of size at least two). A proper module in the power cannot meet several but not all outer fibres, because the touched labels would be a nontrivial module in $R$. It cannot meet all outer fibres either: a site outside it would see both directions among the other fibres, since $R$ has no source or sink. Therefore the maximal proper modules are the five outer fibres, and recursion recovers the three digits without marks. This is a rigid tournament on $5^3$ sites, not just an externally numbered list.

It decodes the affine crossing prescription between its point and hyperplane interpretations by $z+c=x\cdot a$, with $x,a\in\mathbb F_5^2$. This symmetric identification has 25 diagonal ones. A different prescription uses the alternating form $\omega(x,a)=x_1a_2-x_2a_1$ and reads $c-z=\omega(x,a)$; this time all 125 diagonal entries are one. This is still the same affine incidence structure after a separate change of labels on the slope side. It is the alternating version of the [noncommuting address rotations in the Hoffman–Singleton decoder](../moore_tournament_products_5_10_50_20261130/README.md). Both versions have 25 crossings per orbit, crossing Gram $25I+5(J-D)$ (with $D$ the five-site column blocks), rank 101 over $\mathbb Q$, and the inherited Smith list $1^{35},5^{56},25^{10},0^{24}$. Neither decoder supplies the missing site phases: the two panels are **250 orbit labels**, encoded by 125 addresses and an explicit side bit.

## The paired-cell obstruction, even without affine coordinates

Let the order-13 quotient of a hypothetical Moore graph with this equal split be
$$
Q=\begin{pmatrix}U&C\\C^{\mathsf T}&V\end{pmatrix},\qquad
Q^2+Q=56I+13J.
$$
Suppose the two orbit panels are paired one-to-one, so each cell of the proposed 125-cell quotient consists of a paired pair of 13-orbits. Reindex the second panel by that pairing. Equitability of these merged cells is **equivalent** to $U+C=V+C^{\mathsf T}$. The two sides of $U-V=C^{\mathsf T}-C$ are symmetric and skew, respectively, so $U=V$ and $C=C^{\mathsf T}$. The sum and difference panels now carry $P=U+C$ and $M=U-C$. Their principal row-sum eigenvalues are 57 and 7; every remaining eigenvalue is 7 or $-8$. Consequently
$$
2\,\operatorname{tr}C=\operatorname{tr}P-\operatorname{tr}M\equiv50\pmod {15}. \tag{1}
$$
The diagonal equation for $P$ subtracting the row sum says
$$
P_{ii}+\sum_j P_{ij}(P_{ij}-1)=25.
$$
Hence $P_{ii}$ is odd. Since $U_{ii}$ within a cyclic 13-orbit is 0 or 2, every $C_{ii}$ must be odd. If $C$ is Boolean this forces $\operatorname{tr}C=125$, but $250\not\equiv50\bmod 15$. **No Boolean crossing block of any shape admits this 125-cell merging.** In particular, the alternating identification repairs the missing diagonal ones of the dot-product model but still fails the independent spectral trace.

There is a forced replacement: every physical order-13 link has weight at most four. Indeed its offsets in $\mathbb Z/13$ must have distinct nonzero ordered differences, or there is a square. Thus paired diagonal crossing weights are 1 or 3, and if $s$ have weight 3, (1) gives $s\equiv10\pmod {15}$. Weight 3 cannot occur in a cell with $U_{ii}=2$: it would make the induced 26-site cell regular of degree 5. Girth five then forces a degree-five diameter-two Moore graph on 26 sites; the conjugate nonprincipal eigenvalues would have equal multiplicities in dimension 25, impossible.

[Ishida §7.3](https://arxiv.org/html/2606.29183v2#S7.SS3) gives 65 adjacent images for each nonidentity power of the order-13 automorphism. Thus **exactly 30 cyclic orbits** occur overall, five per unoriented step class; the earlier 120 and 210 alternatives were based on trace arithmetic alone. If $U=V$, there are 15 cyclic orbits per panel. The remaining possibilities are
$$
s=10,25,40,55,70,85,100 .
$$
In particular any paired model needs **at least ten triple-weight aligned links**. These are necessary counts, not placements. On each nontrivial order-13 Fourier mode the 250-dimensional matrix has trace $-5$ and only eigenvalues 7 and $-8$. Its cross rank $h$ satisfies $-5\le -h+14(125-h)$ by pairing the internal eigenvalues on the cross image and bounding the two kernels by 7. Thus each nontrivial cross block has rank at most 117, as does the rational crossing block by the inherited trace bound at 30 cyclic orbits.

## Why the 50 construction does not inflate as a first-digit rule

The existing 50-vertex tournament decodes five 10-address Petersen packets, with internal block $2I+5A_{\rm Pet}$, and one neighbour per opposite address. Its row sum is 57 and $B^2+B=56I+65J$. It does not realize the site graph. It also **cannot** be the 50-column coarsening of the affine two-panel 125 board: the latter has a split of 25+25 addresses with all cross weights 1, but any 1-only cut of the Petersen-packet quotient must keep each 10-address packet whole. There is no sum of whole packets equal to 25. [The 50-vertex product](../moore_tournament_products_5_10_50_20261130/README.md) · [Actual partial site contacts](../moore57_petersen_packet_tournament50_20261130/README.md).

A different obstruction applies to using the 125-vertex power as a *single* equitable quotient with links determined entirely by the first differing digit when that digit is the outer one. Allow arbitrary integer weights within each of the five packets of 25, and an arbitrary constant weight on each pair of distinct packets (not necessarily invariant under any rotation). If this were an equitable degree-57 quotient its five packet averages would have off-diagonal entries divisible by 25 and row sums 57. Since this five-by-five matrix must itself satisfy $F^2+F=56I+650J$, its off-diagonal support must be connected and have diameter at most two. Row budget makes the support degree at most two; the only possibility is a pentagon. Each off-diagonal edge weight is then 25 and every diagonal is 7. But entries at pentagon distance two in $F^2+F$ are 625, not 650. Thus the first-digit rule can index the data but cannot itself prescribe all cross-packet weights. It needs lower-digit contact data, unlike the homogeneous outer links in the 50-address quotient.

## Wilson checkpoints and an exact phase-lift test

The [Wilson defect tree](../wilson_defect_trees_20261014c.md) separates the zero aggregate mod $p^2$ from the varying labels and the next digit. The ordinary representatives at $5,13,563$ have respective nonzero next digits $1,4,290$ in $((p-1)!+1)/p^2\bmod p$. There is a literal parallel in these encodings: a coarse graph equation and a phase equation are distinct, even at primes where the scalar Wilson defects agree. The Wilson congruence is **not** used as a hypothesis about a graph.

For the 50-address board put $K=B+8I$ so $K^2=15K+65J$. Its exact local invariant factors for the three primes are:

| Prime | Number of unit factors | Number of factors of valuation 1 | Higher nonzero valuations |
|---|---:|---:|---:|
| 5 | 5 | 25 | 0 |
| 13 | 29 | 1 | 0 |
| 563 | 30 | 0 | 0 |

These are replayed by unit-pivot elimination over $\mathbb Z/p^k\mathbb Z$, followed by division by $p$ on the residual. Over $\mathbb Q$ the rank is 30 from the Petersen eigenspaces and packet means, so the remaining 20 factors are zero. At 5 all three Moore eigenvalues collide; at 13 only 57 and $-8$ collide; at 563 none do. The triple therefore separates three behaviours rather than predicting the same one. In the affine crossing board the actual $1,5,25$ invariant factors give an additional, separate interpretation of the same power ladder.

For an actual 13-lift let $D_{ij}\subseteq\mathbb Z/13$ be the offsets of neighbours from $(i,0)$ to orbit $j$, with $D_{ji}=-D_{ij}$. Use the polynomial adjacency $A(X)$ in $\mathbb F_{13}[X]/(X^{13}-1)$. With $t=X-1$, this is exactly $R_0=\mathbb F_{13}[t]/(t^{13})$, and the all-ones phase sum is $t^{12}$. Require Boolean physical adjacency (including no loops, and the displayed symmetry) and degree 57. Put $L=A(1+t)+8I$ and
$$
\Pi=\frac{1}{15}\left(L+\frac{t^{12}}{15}J\right).
$$
**The physical lift is Moore if and only if $\Pi^2=\Pi$ over $R_0$.** Indeed $L(0)J=65J=0$ in characteristic 13, so the two cross terms vanish in the square, and the idempotence is precisely $L^2-15L=t^{12}J$. Conversely this equality implies the Moore identity mod 13 at each physical entry. Each off-diagonal entry of $A_{\rm physical}^2+A_{\rm physical}$ is a nonnegative integer congruent to one, hence at least one. The row budget leaves exactly 3,249 to distribute among these 3,249 entries, so each is one. This test does not turn formal signed polynomials into actual edges.

Writing $\Pi_0=\Pi(0)$, every formal solution is conjugate to its zeroth digit: the invertible matrix $\Pi\Pi_0+(I-\Pi)(I-\Pi_0)$ intertwines the idempotents and reduces to $I$. The first voltage moment $L_1$ must have zero diagonal blocks relative to $\Pi_0$ and $I-\Pi_0$, since $L(0)L_1+L_1L(0)=15L_1$. These changes of basis need not be permutation gauges. Thus the new exact lift test has both a linear first-digit filter and a Boolean constraint on every later digit.

One cheaper physical filter precedes that calculation: the multisets of **nonzero ordered differences** in each row's $D_{ij}$ must partition the nonzero residues except the internal adjacency offsets $D_{ii}$. This is the same-orbit two-step Moore law, not merely a constraint on how many arrows occur. A size-four offset set exhausts both endpoint budgets. The 52 possible four-sets are one affine orbit represented by $\{0,1,3,9\}$; its bipartite 26-site link is the cyclic projective plane of order 3. It is a local 13-based building block, not a whole packet.

Run **node replay.js** for the unmarked seed, the literal tournament, both affine incidence boards, the modular invariant factors and Wilson digits, the paired trace residues, and the finite 13-offset census. The next constructive choice is between a Boolean two-panel model with its side bit retained and a genuinely weighted paired model with at least ten triple links. Giving all addresses a matching across the two halves is not enough.
