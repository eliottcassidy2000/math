# A tetrahedral sum and independent Hamiltonian closing arcs in one strong tournament

**PROVED.** Any representation of $N$ by at most five positive tetrahedral numbers gives strong tournaments carrying arbitrarily many independently writable bits. Each bit closes its own fixed Hamiltonian path through the entire tournament. All orientations in the resulting cube have the same cyclic-triangle count, and $N$ is recoverable from that count and the order alone. Conversely, the values decoded from this family are exactly those sums of at most five tetrahedral numbers, with zero allowed as the empty sum. The existence of a member for every positive $N$ remains the ordinary five-tetrahedral conjecture. [Ordinary versus generalized tetrahedral numbers](https://vadim.sdsu.edu/maa-pollock-v3.pdf)

## Which independent edge flips preserve the triangle count?

Let $c_3(T)$ count cyclic three-element vertex sets, each once. Given a labelled partially oriented complete graph, an orientation cube independently directs each unspecified pair either way. Write $f_v$ for the number of already oriented edges leaving $v$.

**PROVED.** The statistic $c_3$ is constant over the cube **if and only if** the unspecified edges form a matching and $f_u=f_v$ at the ends of every unspecified edge $uv$. In particular a cube of this kind on $n$ vertices has at most $\lfloor n/2\rfloor$ bits.

Indeed $c_3(T)=\binom n3-\sum_v\binom{d_v^+}{2}$ since every transitive triple has a unique source. For two distinct unspecified edges meeting at $v$, each orientation switch changes $d_v^+$ by $1$ or $-1$. Their mixed difference in the quadratic binomial at $v$ is therefore $1$ or $-1$. No other vertex belongs to both edges, so no other term cancels it. Once the free edges are a matching, switching $uv$ from $v\to u$ to $u\to v$ changes $c_3$ by $f_v-f_u$. This proves both directions and identifies the missing condition when a matching alone fails. [THM-462, triangle count and scores](../../../01-canon/theorems/THM-462-the-cubic-spectrum-of-tournaments-is-gap-free.md)

## Each atom has a full matching of free bits

For $m\ge1$ take the vertices of $A_m$ to be $\mathbb Z/(2m)$. Orient $i\to i+s$ for $1\le s<m$, and leave the $m$ antipodal pairs free. Each vertex has $m-1$ fixed wins. In every completion exactly $m$ vertices have degree $m$ and the others have degree $m-1$. With $T_j=\binom{j+2}{3}$ this gives

$$
c_3(A_m)=\binom{2m}{3}-m\binom m2-m\binom{m-1}{2}
         =\frac{m^3-m}{3}=2T_{m-1}.
$$

Thus the dimension bound is sharp at every even order. At odd order append one vertex beaten by the whole even block to retain the bound. For $m\ge3$ all $m$ bits in the even atom already have fixed spanning path probes. The following order starts at 0 and ends at $m$:

$$
0,1,\ldots,m-3,\quad m-1,\quad m+1,m+2,\ldots,2m-1,\quad m-2,m.
$$

It visits every vertex once and each forward difference is $1$, $2$, or $m-1$ modulo $2m$. Translating this path by $r=0,\ldots,m-1$ probes the arc $r+m\to r$. For $m=3$ the path is $0,2,4,5,1,3$. At $m=2$ the fixed arcs form a directed four-cycle, whose three-edge spanning subpaths end at neighbors. At $m=1$ even the internal path arc would be a free choice. Both small atoms have global probes in the construction below.

## Four vertices make every readout span the whole sum

Take the ordinal sum $U$ of any nonempty list $A_{m_1},\ldots,A_{m_h}$ by directing interblock arcs from earlier to later. Only triangles within single blocks are cyclic. Use at most five blocks with $m_i>1$ and as many $m_i=1$ blocks as desired. These last blocks contribute zero. Ordinal concatenation alone can strand the closing arc because the last block has no return to the first. [THM-1862, order-join reduction](../../../01-canon/theorems/THM-1862-order-join-reduction-principle.md)

Adjoin four vertices in transitive order $a_1,b_1,a_2,b_2$, with $U\to a_j$ and $b_j\to U$ for $j=1,2$. Call the full tournament $G$. Every vertex of $U$ can pass through $a_1,b_1$ to every other, and all four new vertices can both enter and leave $U$. The count is

$$
c_3(G)=2\sum_i T_{m_i-1}+3|U|,
\qquad N=\frac{c_3(G)-3(|V(G)|-4)}2 .
$$

Only cyclic triples with one vertex in $U$ add to the sum. Such a triple uses one ordered pair $a_i\to b_j$, of which there are exactly three. The decoder needs no block labels. Specifying membership in the constructed family still requires its structure.

For a chosen antipodal pair in block $A_m$, first rotate indices so its endpoints are $0,m$. Prepare three runs in that block. At $m\ge3$ split the displayed path into its first vertex, its interior and its last vertex. At $m=2$ use runs $(0,1),(3),(2)$, and at $m=1$ use $(0),(),(1)$. Construct three passes through the ordered blocks, each in increasing block order. Put the target's $j$-th run in the $j$-th pass. Each block earlier than the target puts its vertex 0 in pass two and its remaining vertices in consecutive index order in pass three. Each later block does the same in passes one and two. For a neutral block each piece is a singleton. For a larger block consecutive indices always follow fixed arcs. Join passes one and two by $a_1,b_1$ and passes two and three by $a_2,b_2$. If pass two is empty, $b_1\to a_2$ supplies the required arc.

The resulting order visits every vertex of $G$ once. It starts at the target's first endpoint, ends at its antipode, and all path arcs are fixed before **any** of the $\sum m_i$ bits are written. Its closing arc therefore reads the chosen bit even if all the other bits were changed. This proves simultaneous global readability, including for the smallest two atoms.

Four auxiliary vertices are minimal among wrappers whose every auxiliary vertex has uniform contact with the whole bank. Already take the single block $A_2$ and probe the pair $(0,2)$. Its fixed arcs are precisely the directed four-cycle in cyclic order. A spanning order from 0 to 2 restricts to either $0,1,3,2$ or $0,3,1,2$ on this block. Each restricted order has exactly two successive transitions missing among the fixed arcs. Both need separate detours through the wrapper. A detour leaving and returning to the block needs two distinct vertices with opposite contact directions, since neither type alone can both enter and exit. The two detours in a spanning path have disjoint vertices. Thus even this smallest positive atom forces four, and the preceding construction attains the bound.

For example $17=10+4+1+1+1$ uses $(m_i)=(4,3,2,2,2)$. Four summands cannot make 17: with one 10 the remaining 7 cannot be obtained from three entries in $\{0,1,4\}$, and with no 10 the maximum is 16. Here $|U|=26$, $|V(G)|=30$, $c_3(G)=112$, and all 13 closing bits are free. Adding $k$ neutral blocks changes these last three values to $30+2k$, $112+6k$, and $13+k$. The same decoding always gives 17.

## Combining the bits with an unknown-bias experiment

Fix a representation and sample the free antipodal orientations as independent Bernoulli bits of a common unknown bias. Reading the corresponding closures gives exactly these independent flips while preserving the decoded tetrahedral sum. The Glazer AMM 12592 procedure can consequently read this tape with its critical-run deadline. At a finite stage the tape supports the prefixes that fit its number of bits. Appending neutral blocks supplies a compatible sequence of longer tapes. The physical spanning paths are rebuilt at each order, while all previously written antipodal edges retain their values. For implementation one may inspect a marked edge as soon as it is sampled and construct its finite spanning witness on demand. The randomness assumption is on the orientations. The graph supplies independent controls deterministically. [Glazer's problem statement](https://sites.math.rutgers.edu/~zeilberg/EM26/AMM326.pdf#page=3) · [THM-2225, critical-run extractors](../../../01-canon/theorems/THM-2225-dyadic-critical-run-extractors-and-cyclic-checksum-shell-bisection.md)

## Transporting the same bits through a tetrahedral trade

For two lists with a common sum $S=\sum_i m_i$, both wrapped tournaments have $2S+4$ vertices. Start with the same $S$ labelled vertex pairs in both. Group consecutive pairs into blocks of the prescribed sizes $m_i$, with the first endpoints at positions $0,\ldots,m_i-1$ and their partners at the antipodes. In both graphs exactly the same physical edges are the $S$ free bits with the same orientation convention. Thus one can change the arithmetic state while retaining every revealed coin flip, as well as every as-yet-unread coordinate. For each state the three-pass construction supplies the spanning paths. Fixed auxiliary arcs and the value of the decoder's correction agree. Regrouping can change other intervertex arcs and the routes of the paths.

In the earlier Pollock three-direction trade the lists of $m_i$ are $(t,t+a+b,t+a+d,t+b+d,z)$ and $(t+a,t+b,t+d,t+a+b+d,z)$ for positive integers $t,a,b,d,z$. Their first moments agree, and the third difference of $(m^3-m)/6$ gives height difference $abd$. They therefore yield equal-order tournaments with an arbitrary **common** word of $S$ global closure bits, and their cyclic-triangle counts differ by exactly $2abd$. At $t=a=b=d=z=1$ the lists $(1,3,3,3,1)$ and $(2,2,2,4,1)$ decode 12 and 13. Both have order 26 and 11 shared bit addresses, with triangle counts 90 and 92. This gives an on-demand way to branch on an AMM-extracted decision while retaining the orientation tape in either branch. [Three-switch height displacement](../pollock_chanpak_literal_parity_cube_20261126/README.md)

The Pythagorean two-center trade preserves the same first moment: changing the offsets of a pair centered at $n$ leaves the sum of its block sizes $2(n+1)$ fixed. Consequently its $3,4,5$ card gives four tables on identical physical bit pairs, with cyclic-triangle counts at offsets $0,18e,32e,50e$ for center separation $e$. These transports require the carrier's block partition at each state. They leave open how to reach a representation of each prescribed integer. Local selectors at fixed center can meet every residue and still have density zero. [Pythagorean card and fixed-center obstruction](../pollock_hadwiger_pythagorean_hinge_20261129/README.md)

**FINITE-EXACT controls.** Run **python3 -B pollock.py** here. For every partial orientation of $K_n$ with $2\le n\le5$, literal cyclic-triple counts across its completions verify the iff. Including zero-dimensional faces, the numbers of constant faces are $3,14,148,2984$. A separate run over 42 wrapped banks tests each fixed path edge, all endpoint pairs and the normalized triangle count by literal triples. It includes the single blocks $m=1,\ldots,12$, every ordered triple of blocks $m_i\in\{1,2,3\}$, the five-summand witness for 17, neutral insertions and a bank of twenty neutral blocks. All orientation corners are tested through eight free bits, and four deterministic corners above that size. Checking that every path edge avoids every free pair proves corner independence for each tested path. [Exact verifier](pollock.py)
