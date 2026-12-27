# A physical fork at Fermat heights and the exact cost of changing its sign

**PROVED with finite coefficient tables.** For every $k\ge7$ there is a single strong tournament with $2^k+1$ Hamiltonian paths whose two children $2^{k+1}+1$ and $2^{k+1}+3$ are both obtained by adding one vertex. On this parent, even if **every** contact of that vertex is free, the minimum cost of changing one child to the other is exactly three incident arc reversals. Deleting the new vertex implements the signed parent map in both cases. The lower child is again a parent of the same family. This includes every Fermat number $2^{2^j}+1$ for $j\ge3$, independent of primality.

The [earlier two-source construction](../chanpak_dyadic_collision_ports_20261115/PORTS.md) supplied the same count values. The point here is the **same induced parent**, the classification of all its successful contacts, and a separate determinant test for nontransitive substitutions.

## Which contraction?

Write $H$ for the number of directed Hamiltonian paths. On positive odd integers define
$$
 P(H)=\begin{cases}(H+1)/2&H\equiv1\pmod4\\(H-1)/2&H\equiv3\pmod4,\end{cases}
 \quad
 C(H)=\begin{cases}(H+1)/2&H\equiv1\pmod4\\3H&H\equiv3\pmod4.\end{cases}
$$
For $H>1$, $P$ gives the unique odd parent of $H=2P(H)\pm1$. Suppress the loop at 1 and delete the [two excluded heights](../exclusion_7_21_20261103/PROOF.md) 7 and 21 and all their incident edges. The remaining **numerical addresses** have exactly five roots $1,13,15,41,43$, since every other parent is present and strictly smaller. The four latter roots are $2\cdot7\pm1,2\cdot21\pm1$. All five have [actual witnesses](../signed_doubling_escape_primes_chanpak_20261207/README.md). The assertion that every address has a tournament is still **OPEN**.

Under $H=2n+1$, $P$ becomes $\lfloor n/2\rfloor$ and $C$ becomes the unaccelerated Collatz map. Thus $C$ has $3\to9\to5\to3$ and is not a forest. Its tripling is always physical by ordinal sum with a cyclic triangle. Its halving cannot be universal, since $13\to7$ and $41\to21$. Even when both endpoints exist, deletion alone can fail. After tripling an attained $H\equiv3\bmod4$, $H>1$, deleting a vertex of the triangle returns $H$ and deleting an old vertex returns a multiple of 3. Neither equals $(3H+1)/2$. This is an obstruction for that fixed presentation.

Fermat's Christmas theorem gives an exact geometry on the prime halving branch. For $p\equiv1\bmod4$ prime choose $p=a^2+b^2$. One elementary proof pairs inverses in $(p-1)!$ to get $-1$, hence $u=((p-1)/2)!$ satisfies $u^2=-1\bmod p$. Two of the $(\lfloor\sqrt p\rfloor+1)^2$ pairs in the corresponding square have equal $x+uy\bmod p$. Their nonzero difference has squared norm divisible by $p$ and less than $2p$. For $T_r=r(r+1)/2$ this gives
$$
 P(p)=1+2\left(T_{(|a+b|-1)/2}+T_{(|a-b|-1)/2}\right).
$$
The two obstructed primes are $13=3^2+2^2$ and $41=5^2+4^2$. Both have one zero triangle. Their parents are $1+2T_2=7$ and $1+2T_4=21$. A prime $3\bmod4$ cannot be a sum of two squares by reduction modulo four. The converse test on composite heights needs more information, since $21\equiv1\bmod4$ has no such representation.

For the [signed cycle anchors](../clone_clocks_negative_collatz_20261113/COLLATZ.md), the accelerated plus words $(1),(2),(1,2),(2,1)$ give the maps
$$
 (3x+1)/2,\quad(3x+1)/4,\quad(9x+5)/8,\quad(9x+7)/8 .
$$
Their fixed points are $-1,1,-5,-7$. The three pairs (total halving exponent, odd steps) are $(1,1),(2,1),(3,2)$ with $|2^K-3^m|=1$ in each case. In particular $-5\leftrightarrow-7$ belongs to plus, and $5\leftrightarrow7$ belongs to minus. The mixed list $\{-1,5,-7\}$ requires a sign or ray label. Positive 5 runs to 1 under accelerated plus.

## One induced parent, both children

Use a six-vertex tournament with outgoing bit masks
$$
 (54,12,24,49,34,6).
$$
Substitute any nonempty tournament $U$ for vertex 0 with the same exterior contacts. Renumber the five exterior vertices $0,\ldots,4$ in their previous order. The module beats mask 27 and loses just to vertex 2. Write $h=H(U)$ and $Q=Q(U)$ for the ordered two-path cover count allowing empty slots. The parent is strong because its quotient is strong. Every passage back into $U$ uses vertex 2, so there are at most two visits. The numbers of schedules with one and two visits are 33 and 16, giving
$$
 H=33h+16(Q-2h)=h+16Q .
$$
A schedule is a word of exterior vertices and separated module visits. Each visit receives one nonempty path. The coefficients follow by evaluating at transitive module widths 1 and 2, where $(h,Q-2h)=(1,0),(1,2)$.

Add a vertex $z$ beating exterior mask $E$ and exactly $Y\subseteq U$ inside. At $Y=\varnothing$, $E=27$ yields $2H-h$ and $E=1$ yields $2H+h$. This follows from the same two-width test, since $z$ cannot reenter the module. Both children are strong since $z$ wins and loses at least one contact.

**Complete answer for a transitive chain $U$ of length $m\ge3$.** Here $H=1+2^{m+4}$.

| Requested height | All solutions $(E,Y)$ |
|---|---|
| $2H-1$ | $E=27$, $Y$ any suffix of the chain, including empty and full |
| $2H+1$ | $E=1$, $Y=\varnothing$ |

Thus there are $m+1$ lower insertions and just one upper insertion. The exterior masks differ in three positions and the empty suffix attains the minimum. This measures the [least resistance](../chanpak_decimal_rank_four_20261116/README.md) with the old board fixed and cost one per reversed contact. At $m=2$ an extra upper solution $(31,\varnothing)$ gives cost one, so the range is sharp.

## Proof by the contact tensor

Put $f_E(Y)=(H(\text{augmented board})-H)/2$. Write $S_{ij}$ for minus the mixed second difference of $f$ at the module contact $i$ and the exterior contact $j$. By [THM-5272, the cut formula](../../../01-canon/theorems/THM-5272-cut-form-and-bank-rigidity-for-one-head-over-a-base-the-commutator-carry-of-the-dyadic-and-triadic-steps-and-27-63-1473-1729-in-the-descent-tree.md), this is independent of all other contacts. For mask 27 the new vertex joins the module itself. Set
$$
 \Delta(Y)=\big[H(U+z)-h+16(Q(U+z)-2Q)\big]/2\ge0.
$$
Indeed adding a vertex cannot decrease the path count, by the same cut formula. For $Q$, put the new vertex on either side of each old partition. Subtracting the contact polynomials for $E$ and 27 now gives
$$
 f_E(Y)= f_E(\varnothing)+\Delta(Y)+
 \sum_{i\in Y}\left(\sum_{j\notin E}S_{ij}-S_{i2}\right). \tag{1}
$$
Here $j\notin E$ runs over exterior bits only.

The [finite table](check_resistance.out) gives the following empty-contact values. For $|U|\ge3$, $Q\ge4h$ since cutting a full path after each possible number of vertices gives distinct ordered covers.
$$
\begin{array}{c|ccccc}
E&0&1&2&27&31\\ \hline
2 f_E(\varnothing)&0&16Q+2h&15Q+4h&16Q&21Q-18h
\end{array}
$$
Every other mask gives at least $16Q+8h$, by comparing its linear coefficients at $Q=4h$ and its slope thereafter.

For a fixed $i$, denote by $A_q,B_q$ the numbers of ordered covers of $U$ by $q$ nonempty paths whose first path starts, respectively ends, at $i$. The five columns below express $2S_{ij}$.
$$
 \begin{array}{c|rrrrr}
 &0&1&2&3&4\\\hline
 A_1&15&15&21&17&19\\
 B_1&5&7&3&9&9\\
 A_2&34&31&16&37&41\\
 B_2&5&6&5&10&8\\
 A_3&14&14&0&18&20
 \end{array}
$$
To reproduce, count quotient words with $z$ immediately between $j$ and a module visit, ignoring only the two contacts at $z$. Each contributes one to minus the second difference of the full count, since one contact is a win and the other a loss. Mark that visit first in the ordered cover. At most three visits occur, because returns require vertex 2 or $z$. The $B_3$ row is zero.

Cutting after each proper nonempty prefix gives $A_2\ge2A_1$. Also $A_2+A_3\ge(Q-2h)/2$. Of the nonempty two-path covers, half have $i$ in the first path. If it does not start there, split before it, taking the suffix first, the prefix second and the untouched path third. This is injective.

Consequently for $j\ne2$ the table gives $2(S_{ij}-S_{i2})\ge12(A_2+A_3)$. Summing these four differences gives at least $66(A_2+A_3)$ in the doubled units. Thus for $E\ne27,31$ every included $i$ adds at least $3(Q-2h)$ in (1), and at $E=0$ at least $33(Q-2h)/2$. The latter exceeds $8Q+(h+1)/2$ since $Q\ge4h$ and $Q>4$ for $|U|\ge3$. These bounds and the empty-contact table leave only $E=1,Y=\varnothing,h=1$ outside masks 27 and 31, even for arbitrary $U$.

For a chain, $\Delta(Y)=0$ for suffixes. Any inversion $i<j$ with $i\in Y,j\notin Y$ gives
$$
 Q(U+z)-2Q\ge 2^{m-d}(3^{d-1}+1)\ge2^m,\qquad d=j-i .
$$
Indeed put both ends and $z$ in one slot, in either order of slots. Choose the $m-d-1$ outside sites freely. For $t$ intervening sites in that slot, the cycles through $z,i,j$ add $2^t+[t=0]$ paths by the [one-apex inversion formula](../../../research/chan-pak-one-apex-all-modulus-buffered-bit-compiler.md). Summing gives the bound. Also $H(U+z)-1\ge2$. Therefore at mask 27 the inversion overshoots both targets. At mask 31, (1) becomes $f_{31}(Y)=\Delta(Y)+\sum_{i\notin Y}S_{i2}$, using the zero cut with all contacts won. The inversion again overshoots because at least one positive summand remains.

## The last mask is a determinant

Suppose $U=X\to Z$, both parts nonempty, and $z$ beats all exterior vertices and exactly $Z$ inside. Write $h_X,Q_X,h_Z,Q_Z$ for the two profiles. The exact result is
$$
 H_{\rm new}-2H=5Q_Xh_Z-16h_XQ_Z-h_Xh_Z
 =\det\begin{pmatrix}5Q_X-h_X&16Q_Z\\h_X&h_Z\end{pmatrix}.
$$
Indeed a return to either part requires exterior vertex 2. The new head is beaten only by $X$ and the later part cannot reach $X$ without 2. Thus the count is bilinear in the two profiles, determined by four checks at widths 1 and 2 in each part. The [checker](check_resistance.py) gives $H_{\rm new}=32Q_XQ_Z+h_Xh_Z+5Q_Xh_Z-16h_XQ_Z$.

For a chain split after $a$ of $m$ positions the target requires $5\cdot2^a-16\cdot2^{m-a}\in\{0,2\}$. Zero is impossible and the value two forces $a=1$, which fails by size. The empty suffix was covered by the table and the full suffix gives a source. This proves the classification.

For general modules the determinant must be $\pm1$, so the two fractions in its columns are Farey neighbors. This is an exact test with actual positive examples. Take $X$ transitive of size six. Then the determinant is $319h_Z-16Q_Z$. The [nine-vertex witnesses](check_resistance.py) give

| $(h_Z,Q_Z)$ | parent | child | sign |
|---|---:|---:|---:|
| $(767,15292)$ | 15,659,775 | 31,319,551 | $+$ |
| $(1153,22988)$ | 23,540,865 | 47,081,729 | $-$ |

Both contractions are literal vertex deletions. This [arithmetic tensor](../../../research/chan-pak-zero-fiber.md) retains a two-path count beyond the scalar height. The unresolved part is supplying an appropriate presentation for every requested parent and sign. No single fixed presentation was assumed in the numerical forest.

Run **python3 -B check_resistance.py**. The script counts all exterior words for the interaction table, checks all 32 homogeneous masks, exhausts contacts at chain lengths 1 through 3 and verifies the two determinant examples.
