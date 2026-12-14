# The rank drop at seven, the 39 prefix readings, and two knight tours

**PROVED.** One column of overlap in a binary Pascal board costs exactly two line dimensions at dyadic widths, one just after a dyadic width and none otherwise. On the $8\times8$ board there is a line basis indexed by the actual fifteen prefix nodes and their 24 incidences with descendant leaves. The two redundant coordinates at spacing seven lie on the same leaf chain. For two fixed closed knight tours the exact one-anchor probe costs become 56 and 55, respectively.

The [sampling theorem](PRIME-BOARD-SPAN.md) gives affine span for actual prime boards. The [ordinary line theorem](../chess_four_line_rank39_knight_probes_20261204/README.md) gives the full-board kernel. The [weighted flag](../fifteen_flag_39_and_joint_marks_20261204/README.md) gives the incidence budget. The older 15+24 split left open how to assign *individual* diagonal probes to incidences. The [one-anchor result](KNIGHT.md) rules out the tempting 62-probe shortcut on unrestricted boards. Here the extra datum is the horizontal position of a ghost relative to the overlap.

## One-column overlap at all widths

Use $m$ rows, $n$ columns, $m\ge5,n\ge4$, also allowing $m=n=4$. A cell $(a,b)$ of the sampled board, indexed from zero, reads the binary polynomial $X^b(1+X)^{a(n-1)}$ on a base word. Thus the horizontal stride is one and the vertical stride $n-1$. An overall dyadic dilation gives the same formulas. Ordinary lines are rows, columns and both families of unwrapped diagonals.

**Theorem.** The line rank on these boards is
$$
 3(m+n)-9-\delta(n),\qquad
 \delta(n)=
 \begin{cases}
 2& n=2^h,\\
 1& n=2^h+1,\\
 0&\text{otherwise}.
 \end{cases}
$$
At vertical spacing at least $n$, the leading degrees are distinct so there is no loss. On prime widths $n\ge5$, a loss at spacing $n-1$ therefore characterizes Fermat primes. Indeed if $h$ has an odd factor greater than one then $2^h+1$ factors. This applies to any such prime, regardless of the number of Fermat primes.

**Proof.** For a general board the full line kernel is the set of polynomials
$$
 (x+1)(y+1)(x+y)(1+xy)Q(x,y),\qquad
 \deg_x Q\le m-4,\quad\deg_y Q\le n-4.
$$
This is the rectangular version of the four-factor theorem, with $x$ marking rows and $y$ columns. The $(m-3)(n-3)$ translates of the generator are independent. Its occupied columns by row are $\{1,2\},\{0,3\},\{0,3\},\{1,2\}$.

The sampled space has exactly $m-1$ independent defining constraints
$$
 E_a=B_{a+1,0}+\sum_{j=0}^{n-1}s_j B_{a,j}=0,\quad
 s_j=\binom{n-1}{j}\bmod2,\qquad 0\le a\le m-2 .
$$
These are the only constraints since the leading degrees fill the interval from 0 through $m(n-1)$. The loss is the dimension of the combinations $\sum c_a E_a$ vanishing on every full-board ghost, by duality.

Put $c_{m-1}=0$, $d_i=c_i+c_{i+1}$ for $0\le i\le m-2$, and
$q_j=s_j+s_{j+1}=\binom n{j+1}\bmod2$. The $d_i$ are independent coordinates for $c$. Testing a ghost translated by $(i,j)$ gives exactly
$$
 [j=0]d_i+q_{j+1}(d_i+d_{i+2})+(q_j+q_{j+2})d_{i+1}=0
 \quad(0\le i\le m-4,\ 0\le j\le n-4).
 \tag{1}
$$
Indeed the two outer rows contribute $q_{j+1}(c_i+c_{i+3})$, the middle two contribute $(s_j+s_{j+3})(c_{i+1}+c_{i+2})$, and only a translate against the left edge meets the first term of $E_a$. The coefficient $q_j$ is one exactly when $j+1$ is a binary submask of $n$.

* At dyadic $n$, all $q_j$ vanish. Only $d_{m-3},d_{m-2}$ remain free.
* At even nondyadic $n$, the equation at $j=0$ kills either all $d_i$ or all $d_{i+2}$ in the range of (1), according as the twos bit of $n$ is zero or one. Some even proper submask $u$ lies in $[3,n-2]$. At $j=u-2$ the equation gives $d_i=d_{i+2}$ since $q_j=q_{j+2}=0$. Together they kill every $d$.
* At $n\equiv3\bmod4$, the equation at zero gives $d_{i+2}=0$. At $j=1$, $q_2=1$. Equation (1) then gives $d_i=(q_1+q_3)d_{i+1}$, forcing all remaining entries to vanish by descending induction.
* At $n\equiv1\bmod4$, the equation at zero gives $d_i=d_{i+1}$, while $j=n-4$ gives $d_{i+1}=0$. Only $d_{m-2}$ can survive. It does so exactly if $q_{j+1}=0$ for every $1\le j\le n-4$. The absence of a binary submask of $n$ in $[3,n-2]$ says precisely $n=2^h+1$ in this case.

**Geometric form at dyadic width.** Each $E_a$ equates $B_{a+1,0}$ to the previous row total $R_a$. A full-board ghost already has zero rows and zero corner cells. It survives exactly when the entire left column vanishes, or equivalently $y\mid Q$. Thus the new kernel is the ordinary ghost space on the board with that column removed. Its dimension is $(m-3)(n-4)$. The two new line identities are
$$
 B_{m-1,0}=R_{m-2},\qquad
 B_{0,0}=C_0+\sum_{a=0}^{m-2}R_a .
$$
Both corner bits are singleton diagonals. This explains why loss of seven ambient coordinates at $8\times8$ kills only two readings. The other five dimensions come from previously invisible boards.

With the ordinary line observations already present, any closed knight tour supplies the exact missing $(m-3)(n-4)$ binary probes for complete board recovery at dyadic width. All edge XORs fix a board up to complement and a corner diagonal fixes that complement, so a basis extension along the tour works. Necessity follows by dimension. For other widths the analogous count is $(m-3)(n-3)-(m-1)+\delta(n)$.

## A physical basis for the marked 39

Fix columns $0,\ldots,7$ in binary order. Mark leaf $b$ with row total $R_b$. At each internal prefix interval $I$, take the sum of the columns in its left child. These 15 measurements recover all margins by child subtraction from the known total. For each $b\in I$ add one individual full diagonal **through a cell $(a,b)$ with $a\in I$**. Write $S_j$ for $a+b=j$ and $D_j$ for $a-b=j$. The width of $I$ and the leaf $b$ determine the reading in this table.

| Width / $b$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| 2 | $S_0$ | $S_1$ | $D_1$ | $S_5$ | $S_9$ | $D_{-1}$ | $S_{13}$ | $S_{14}$ |
| 4 | $S_2$ | $S_3$ | $D_{-2}$ | $S_4$ | $S_{10}$ | $S_{12}$ | $S_{11}$ | $D_{-3}$ |
| 8 | $D_7$ | $D_6$ | $D_5$ | $D_4$ | $D_{-4}$ | $D_{-5}$ | $D_{-6}$ | $D_{-7}$ |

Every incidence crosses to the opposite child except at $(0,0)$ and $(7,7)$. This is optimal. At width two, allowing only the opposite child would give at most four sums and two differences, hence at least two same-child choices are necessary for eight independent readings. The flag here is marked by a choice of axes, order and probes. Its weights are exactly
$$
 8(1)+4(1+2)+2(1+4)+1(1+8)=39 .
$$

**Independence over $\mathbb F_2$.** If all readings vanish, the board polynomial is $P=(x+1)(y+1)Q'$ because its margins vanish. The only omitted sum indices are $6,7,8$ and the only omitted differences are $0,2,3$. Both $P(t,t)$ and $P(t,t^{-1})$ vanish to order at least two at 1. Thus the first is $\alpha t^6(1+t)^2$ and the second $\beta(1+t)^2$. Consequently $Q'(t,t)=\alpha t^6$ and $Q'(t,t^{-1})=\beta t$. The values and first derivatives at 1 agree because the two parametrizations have identical tangents in characteristic two. Hence $\alpha=\beta=0$. So these 39 coordinates recover the full line map, proving independence by its rank.

On the spacing-seven mesh the two corner identities remove $S_0$ and $D_7$. These are both incidences of the **leftmost leaf**, one at width two and one at the root. All other 37 readings remain independent by the rank theorem. The 24 diagonal tokens thus have an actual position and an explicit loss rule. The general dyadic prefix budget $(h+2)2^h-1$ agrees with the ordinary line rank $6\cdot2^h-9$ only for $h=2,3$ among $h\ge2$, so the full flag basis cannot persist at larger sizes.

## Reverse problem, obtaining the lines by knight probes

**FINITE-EXACT.** At spacing seven on $8\times8$ take one absolute cell and chosen edge XORs from one of two *fixed* closed tours, with an affine decoder. Number cells by $8a+b$ and edges by the zero-based position of the first endpoint in the linked cyclic order.

| Tour | minimum probes | anchor cell | omitted edge positions |
|---|---:|---:|---|
| [Earlier matched-square tour](palette_8_knight.py) | 56 | 0 | 20,21,23,26,40,41,54,58,62 |
| [Full-board optimal tour](KNIGHT.md#attaining-63) | 55 | 33 | 3,15,22,24,30,34,44,53,59,63 |

For each upper witness, the mesh polynomials of the retained probes have the indicated rank and adjoining all 46 line readings leaves it unchanged. The anchor must be included in this computation. Deleting the boundary edges of a candidate ghost does not by itself check whether the anchor kills that ghost or some unintended invisible combination survives.

**Lower certificate.** A set of $58-r$ probes leaves at least $r-1$ independent unconstrained directions on the 57-dimensional mesh. To rule out cost $L-1$, set $r=58-L$. If a cheaper decoder worked, add arbitrary tour probes up to cost $L-1$. There are $8+r$ omitted edges. Its kernel must contain an $r$-dimensional space of mesh ghosts whose edge words are supported on those omitted positions. The edge map is injective on ghosts because no nonzero constant board vanishes on a singleton diagonal.

Enumerate the $2^{20}-1$ nonzero XORs of the translated ghost generators avoiding column zero. For the first tour only eleven edge words have weight at most ten, with multiplicities $1,2,8$ at weights $6,8,10$. No two independent ones have union of supports of size ten or less. On the second tour only eighteen have weight at most eleven, with multiplicities $1,3,4,10$ at weights $2,6,8,10$. No three independent ones fit inside eleven positions. This proves the stated minima. Optimizing the spacing-seven problem over all tours remains open.

All these affine lower bounds transfer to the actual [prime-board bands](PRIME-BOARD-SPAN.md) once the sample spans the indicated space. No linear recovery theorem by itself forces a moving winner path through a specific mismatch, since the losing parent is selected by comparing integer heights.

Run **python3 -B knight_rank_seven.py** in this directory for the [checker](knight_rank_seven.py). It computes the two exact tour certificates and prefix ranks, and samples the general formula for widths 4 through 64 at heights 5, 6, 9 and the square height.
