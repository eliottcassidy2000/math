# Full cuts, hidden triangle patterns, and a four-site recovery construction

Let $A$ be the adjacency of a labeled tournament $T$. Its *site-cut table* records $s_T(L)=\operatorname{rk}_2A_{L,R}+\operatorname{rk}_2A_{R,L}$ for every bipartition $L,R$ of all sites. A *triangle probe* asks whether one specified induced triple is cyclic, equivalently whether its conditioned input-versus-output entropy is three or two bits. Let $H$ count ordered spanning directed paths.

**FINITE-EXACT.** At orders seven and eight, the full cut table plus at most one adaptively selected triangle probe determines $H$. Both orders have examples requiring one. On the same data the entire labeled cyclic-triple pattern requires four probes in the worst case at order seven and three at order eight. The inherited six-site result was one adaptive probe for either task; six fixed probes were necessary for the full pattern. The six-site theorem uses 31 labeled cut values and its only height ambiguity is 27 versus 33. [Six-site probe theorem](../tournament_entropy_six_probe_panels_20261202/README.md)

**PROVED for all orders.** On $n$ sites, even with every mixed site cut available, the worst-case number of additional triangle probes to recover the labeled cyclic-triple pattern is at least $\lfloor n/6\rfloor$. The examples below all have the same height within each family. They leave open whether more than one extra bit is ever necessary for $H$ itself. A different construction allows operational recovery: applying a fixed four-site substitution to every site makes the added tournament's ordinary cut function reproduce every conditioned site cut of the original tournament.

## Finite spectrum of ambiguities

Each row counts cut functions up to a simultaneous permutation of the sites. For a fixed labeling of such a function, the deck counts and optimal adaptive depths are as follows.

| Order | Distinct labeled cyclic decks in the fiber | Optimal depth | Cut-function orbits |
|---:|---:|---:|---:|
| 7 | 1 | 0 | 243 |
| 7 | 2 | 1 | 14 |
| 7 | 4 | 2 | 7 |
| 7 | 8 | 3 | 1 |
| 7 | 12 | 4 | 2 |
| 8 | 1 | 0 | 3,481 |
| 8 | 2 | 1 | 38 |
| 8 | 8 | 3 | 1 |

Of the 267 seven-site cut-function orbits, 263 have one height and four have two heights separable by one probe. Of the 3,520 eight-site orbits, 3,512 have one and eight have two separable by one probe. The two twelve-deck fibers at seven sites have respective constant heights 135 and 147. The eight-deck fiber at eight sites has constant height 633.

The exact calculation starts from the repository's [complete order-eight tournament representatives](../../../session212/cycle-spectrum/tournaments8.txt). The 456 representatives with a sink give the seven-site isomorphism classes by deleting that sink, since adjoining a sink is inverse up to isomorphism. For each tournament the replay evaluates all cuts over $\mathbb F_2$ and counts paths by subset dynamic programming. Sites are sorted by an invariant histogram of cut sizes and values over cuts containing the site. Within every tied group it considers **every** bijection and minimizes the labeled cut table lexicographically. All minimizing labelings contribute their own cyclic decks to that canonical table. This includes symmetries of the cut function that fail to preserve tournament arcs.

Given a finite set $D$ of candidate decks, split it at each nonconstant triple and choose the split minimizing one plus the worse optimal depth of its two children. For deck recovery the recursion stops at a single candidate. For height recovery it stops when all remaining candidates have the same height. Thus the counts describe optimal binary-query trees.

## Why independent choices can remain hidden from all mixed cuts

For a cut through a module, write $M$ for its forward crossing matrix. Use $u$ for the all-ones column on its left and $v^\top$ for the all-ones row on its right. Record the four binary ranks
$$
\operatorname{rk}M,\quad \operatorname{rk}\binom{M}{v^\top},\quad
\operatorname{rk}(M\;u),\quad
\operatorname{rk}\begin{pmatrix}M&u\\ v^\top&0\end{pmatrix}.
$$
For matrices of the same shape these ranks classify $M$ up to changing its left and right bases while preserving the two marked boundary vectors. To see this, regard $M:V\to U$ as a linear map. The middle ranks determine whether $u\in\operatorname{im}M$ and whether $v^\top$ annihilates $\ker M$. When $u$ is outside the image, take a complement containing it. When $v^\top$ is nonzero on the kernel, take a complement to the kernel inside $\ker v^\top$. The marked objects in the complementary spaces can be taken to standard basis vectors or covectors. Identify $V/\ker M$ with $\operatorname{im}M$. When both marked objects are present on this common space, their only additional invariant is the pairing $v^\top x$ for $Mx=u$, which is zero or one. Row and column elimination gives the last bordered rank as $\operatorname{rk}M$ plus this bit. A basis with one prescribed vector and covector exists exactly as specified by their pairing. Empty sides give the same conclusion directly.

If two labeled modules have equal four-rank signatures on each internal cut, they can be substituted for one another in any homogeneous tournament exterior without changing **any** site-cut entropy. For a cut splitting the module, every exterior column against its rows is zero or $u$, and every exterior row against its columns is zero or $v^\top$. The boundary-preserving basis changes therefore carry the whole forward matrix to the new one, acting as the identity on exterior coordinates. Apply the same argument to the complementary local cut for the backward matrix. Whole-module cuts require only uniform external arcs.

The following six-site pair has equal four-rank signatures on all 62 ordered nontrivial cuts, as checked by the replay. Each integer lists the outneighbors of one site as a bitmask:
$$
 A=(6,24,50,21,33,11),\qquad B=(20,9,26,49,34,7).
$$
Both have height 45. The relabeling $(0,4,2,5,1,3)$ takes $A$ to $B$, but the labeled triple 012 is transitive in $A$ and cyclic in $B$.

In an ordered join of $k$ independent copies of $A$ or $B$, every raw site cut is unchanged by each substitution, even when it splits all $k$ blocks. There are $2^k$ distinct labeled decks, and no mixed-block triple is cyclic. One query in each block suffices, while any unqueried block can be exchanged without changing previous replies. Arbitrary transitive singleton padding preserves this lower bound at every $n\ge6k$. The path count on this family is $45^k$.

## Recovering induced cuts from one fixed tournament substitution

Let $F$ be the strong tournament with row masks $(6,8,10,1)$, with split $\{0,1\}\mid\{2,3\}$. Its forward two-by-two block is $I_2$, while the reverse-transposed block is $J_2+I_2$, the transposition matrix. Replace each site of an arbitrary $T$ by $F$, directing all arcs between copies according to $T$. The original sites and each copy's split are marked.

Fix any disjoint sets $L,R$ of original sites, and let $W$ be the remaining sites. Put each copy indexed by $L$ entirely left, each indexed by $R$ entirely right, and split each copy indexed by $W$ according to its marked split. The resulting full cut of $T[F]$ satisfies
$$
s_{T[F]}(\mathrm{cut})=4|W|+
\operatorname{rk}_2 A_{L,R}+\operatorname{rk}_2 A_{R,L}.
$$
Indeed in either directional matrix each split copy gives an invertible pivot $P$ with $\mathbf1^\top P^{-1}\mathbf1=0$ in $\mathbb F_2$. The exterior-to-module and module-to-exterior entries are constant on the corresponding pair of sites. The Schur complement correction is therefore zero. Eliminating successive split copies contributes two to each directional rank per copy. The unsplit copies then give repeated rows and columns, which preserve the rank of the original block.

Consequently a reader supplied with this one marked blowup and its raw cut values can read any induced-site singleton entropy, including at a distinguished site of a triple. The two incident arcs point both in or both out exactly when the triple-site reading is 1; otherwise it is 2. The [sharp marked-triple reconstruction](../chanpak_absolute_entropy_27_31_33/GEOMETRY.md) now recovers the original tournament up to global converse, hence also its height. This recovers the information by altering the tournament whose cut function is measured.

Four sites are smallest for a **fixed split that erases one omitted module with just a fixed additive rank cost in every homogeneous exterior**. Attach one external site on one side and test each possible uniform direction. Since one directional rank is unchanged and the other can only increase, the all-ones boundary row must lie in the row space of both the local crossing matrix and its entrywise complement. Putting the external site on the opposite side similarly forces both column spaces to contain their all-ones columns. For a nonempty split on at most three sites, at least one side has size one. On a one-row split this would force both that row and its complement to be the all-ones row; transpose handles the one-column case. An empty side also fails the one-external-site test. Thus a smaller module with this universal fixed-split property cannot realize the construction.

## Exact replay

From the repository root, compile the C++17 rank census and run the standard-library Python decision-tree and module checks. The latter also verifies the four-site identity for every disjoint choice of $L,R$ in every labeled tournament of orders three and four.

```sh
c++ -O3 -std=c++17 05-knowledge/results/fermat_signed_collatz_triangle_probe_20261202/entropy_check.cpp -o /tmp/fermat_entropy_check
python3 -B 05-knowledge/results/fermat_signed_collatz_triangle_probe_20261202/entropy_check.py /tmp/fermat_entropy_check
```
