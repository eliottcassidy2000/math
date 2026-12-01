# The one-element field, two sheets, and what a half pair can mean

**Scope.** Exact finite-set and counting statements. Here $\mathbb F_1$ refers to standard torified or rank-zero/coordinate points, not a field with ordinary addition. The Golden ring mod 11 remains $\mathbb F_{11}\times\mathbb F_{11}$. None of the shadows below supplies a degree-57 graph, a tournament with 21 paths, or a proof of the full Chan–Pak conjecture.

## 1. Two nested coordinate-set counts

In the [torified Grassmannian](https://pure.mpg.de/pubman/item/item_3122270_3/component/file_3122271/Lorscheid_torified_2011.pdf) viewpoint, also explained in [Lorscheid's lectures](https://lorscheid.org/notes/Lectures_on_F1.pdf), the coordinate points of $\mathrm{Gr}(2,n)$ are indexed by two-element subsets of a chosen $n$-element coordinate basis. Its Schubert cell count at $q=1$ is $\binom n2$. Thus the four Fibonacci–triangular labels $1,3,21,55$ are exactly the coordinate pair counts for $n=2,3,7,11$. These are input sizes $2,3,7,11$, not the four Moore degrees. Nor do 6 and 10 here stand for genuine finite fields.

For $n=3,7,11$, orient the labels of $\mathbb F_n$ by the Paley rule. Square-affine maps act regularly on unordered pairs: exactly one ordering of the image pair gives a square multiplier, after which there is a unique translation. For $n=2$ the unique pair is just a point. This supplies a uniform *pair action*, not a hierarchy of induced Paley tournaments.

The other list $0,1,5,55$ has a second exact realization on the $n=11$ coordinate set. In the [eleven-square fifth-return board](../eleven_squares_integer_zeckendorf_atlas_20261201/README.md), choose one labeled pair $e$ and write its midpoint as $a$. There is a flag of actual sets
$$
\varnothing\ \subset\ \{e\}\ \subset\ M_a\ \subset\ \binom{\mathbb F_{11}}2,\qquad
M_a=\{\{a-h,a+h\}:h\in(\mathbb F_{11}^{\times})^2\}.
$$
The four sizes are $0,1,5,55$. Each of the 11 midpoint rows contains 5 pairs. This is a marked coordinate counting model; it does not identify a Moore graph with a Grassmannian. In the [previous Moore note](../moore55_level11_signed_fibonacci_diagonals_20261201/README.md) the same integers arose separately as $d-2$ for candidate degrees $2,3,7,57$, with 55 the actual centered deformation.

**A limit to geometric nesting.** There isn't even a regular seven-vertex subtournament of the eleven-vertex Paley tournament. More generally, let a doubly regular tournament have odd order $N$, skew matrix $K$ with $KK^{\mathsf T}=NI-J$ and $K\mathbf1=0$, and a regular induced subtournament on $m$ vertices. Put $k=N-m>0$. Then $K\mathbf1_S$ vanishes on those $m$ vertices, and on the complement equals the negative centered outdegree score of the complementary tournament. Taking norms gives $mk$. In any tournament on $k$ vertices the squared centered-score sum is
$$
\sum_i(2d_i^+-(k-1))^2=k(k^2-1)/3-8c_3.
$$
Indeed $\sum_i\binom{d_i^+}{2}=\binom k3-c_3$. Consequently the complementary triangle count would have to be
$$ c_3=\frac{k(k^2-1-3m)}{24}. $$
For $(N,m,k)=(11,7,4)$ the right side is $-1$. Thus the coordinate Grassmannian inclusions exist, but the regular orientations do not follow them. This is a rigorous second example of a missing realization at 7, not an implication about Hamiltonian path counts.

## 2. Golden diagonal points and the metagraph mark

The signed lifts in the previous note reduce as $L(-55)=(1,1)$ and $L(+55)=(0,0)$. They are the unit and zero of the split ring, lying among the four Boolean idempotents. Under **factor exchange** the two diagonal idempotents are fixed, and $(1,0),(0,1)$ form one free pair. This yields a precise small shadow: all four have mark $(2,4)$. The singleton consisting of the full-support idempotent and the empty set of idempotents have marks $(1,1)$ and $(0,0)$, respectively. If instead one counts the *two supported sheets* of the full idempotent and lets exchange act on those sheets, the mark is $(0,2)$. A fixed point of the subset action is not the same as pointwise-fixed support. Here a mark is $(\#\text{fixed points},\#\text{all points})$ of a finite $C_2$-set. It is not a ring-valued reduction of the signed Fibonacci integers to a field of characteristic one.

Do not confuse exchange with the **fifth return** $\Sigma(\alpha,\beta)=(\alpha,-\beta)$. Under that action $L(+55)$ is fixed, while $L(-55)$ belongs to the two-element orbit $[(1,1)]$. On passing through the paper's reciprocal dictionary this orbit is the actual pair $\{0,2\}$, one of the five pairs in $M_1$. Factor exchange and fifth-return sign reversal answer different questions.

For any $C_2$-set with $f$ singleton orbits and $b$ free orbits, the mark is $(f,f+2b)$. The free pair generator is $(0,2)$ and a proposed half of it is $(0,1)$, which is **not** an integral Burnside mark, not even of a virtual set: the difference of the two coordinates must be even. After inverting 2 the missing mark does appear, but that is a rationalization, not a finite set. See [tom Dieck on Burnside marks](https://ncatlab.org/nlab/files/tomDieckRepresentationTheory.pdf).

There is an exact distinction in the tournament metagraph. In the fixed Hamiltonian-path presentation, tilings form an $m$-bit cube. Let $\tau$ permute positions by the axis flip (converse on classes) and $\phi$ complement all bits. They commute. Call $\{t,\phi t\}$ blue when $\tau t=t$, black otherwise. For $n\ge3$ at least one tile position is fixed by $\tau$, so $\tau t=\phi t$ is impossible there. Thus:
* a blue flip pair is fixed pointwise by $\tau$;
* every black flip pair is exchanged with a **different** black flip pair under $\tau$.

Between any two converse-merged class nodes, including the case of a loop, the number of black flip edges is consequently even. Dividing those edges by two is a **true orbit quotient**, not inserting a half edge. The proof respects every pair of nodes, not just the total. At each merged node the mark of its attached tiling slots has the same form $(f,f+2b)$; a paired converse node has $f=0$, while a self-converse node has odd $f$ because its presentation fibre has odd size. In particular merging is not a rule that lets an odd single endpoint be silently supplied by the black edges.

The cube itself is the set of coordinate points of $(\mathbb P^1)^m$. This model also exposes a subtle failure of using only $q\to1$. If $\tau$ has $s$ fixed tile positions and $r=(m-s)/2$ transpositions, then both $\tau\mathrm{Frob}_q$ and $\tau\phi\mathrm{Frob}_q$ have
$$
(q+1)^s(q^2+1)^r
$$
fixed points on $(\mathbb P^1)^m(\overline{\mathbb F}_q)$. On each transposed factor pair, the coordinate choices are parametrized by $\mathbb P^1(\mathbb F_{q^2})$; on a fixed coordinate the ordinary count is $q+1$, and for $\phi$ the equation is $x^{q+1}=1$, again with $q+1$ distinct roots. Yet on the $\mathbb F_1$ coordinate skeleton, $\tau$ has $2^{s+r}$ fixed points and $\tau\phi$ has **zero**. Thus ordinary twisted point-count polynomials cannot recover the metagraph's twinned colors by simply evaluating at one. Retaining marked coordinate strata is essential.

## 3. A half pair is a fixed trace, not an ordinary path count

Let $Z_T(t)=\sum_P t^{|P|}$ over disjoint packs of directed odd cycles, including the empty pack. The [Rédei–Berge formula](https://arxiv.org/abs/2307.05569) gives $H=Z_T(2)$. At $t=1$ the uncolored finite object just counts packs. There is a concrete torified realization of the whole shifted polynomial: take the disjoint union over packs of $(\mathbb P^1)^P$. Its ordinary finite-field point count is $Z_T(q+1)$, and its coordinate-point count at $q=1$ is $H$. Thus every disjoint unordered pair has **four** coordinate points. A raw half-pair is not hidden anywhere in that ordinary count.

However a **converse-twisted trace** legitimately sees two out of those four. An involutive anti-automorphism $c$ sends a cycle to its relabelled reverse. On the color set $\{0,1\}^P$ it permutes the coordinates indexed by the cycles. If $c$ exchanges the two cycles of a disjoint pair, just the two constant colorings are fixed. This is an actual two-point diagonal (and geometrically a $\mathbb P^1$ inside $(\mathbb P^1)^2$), not half of an integral ordinary pack. On a $c$-stable pack, the number of fixed coordinate points is $2^{o(P)}$ with $o(P)$ the number of $c$-orbits of cycles in it. Over $\overline{\mathbb F}_q$, the twisted Frobenius count is $\prod_{\mathcal O}(q^{|\mathcal O|}+1)$, by following the coordinate around each orbit. Here it **does** specialize at one to the desired trace, since the action only permutes factors.

There is an equivalent ordered-pair diagnostic. Let $O$ be the two orders of every disjoint pair and let $s$ swap the order. The two involutions $s,c$ commute, and $s$ is free. The $c$-fixed unordered pairs number
$$
\frac{|\operatorname{Fix}_O(c)|+|\operatorname{Fix}_O(sc)|}{2}.
$$
The first sector fixes each member, while the second exchanges the members. Both numerators are even individually. If $c$ is an involutive anti-automorphism of a tournament, it has at most one fixed vertex (an arc between two fixed vertices could not reverse). A $c$-fixed odd cycle needs a fixed vertex because its vertex set has odd size. Therefore **two disjoint odd cycles cannot be fixed individually**. In this case the crossed sector is the only fixed-pair sector, exactly where half weighting arises in the graded trace.

**Concrete control.** Take an ordered join of two directed triangles, with $c$ exchanging the two blocks and reversing cyclic order within the labels. Its ordinary count is 9. The switched pair has four ordinary colorings and two fixed ones. The two singleton packs are exchanged and contribute no fixed colorings, so the total fixed trace is 3, not 7. In general that switched pair forces a loss of at least **six** in the full trace: two from the pair and four from the exchanged singleton cycles. Thus freezing the singleton inventory and adding only two from a half-pair is valid as a *graded mixed statistic*, but not as the full fixed trace. Also, a packing trace is not the Hamiltonian-path reversal trace by automatic equivariance: a single directed triangle with its transposition anti-automorphism already has three fixed packing colorings under pure reindexing but just one fixed Hamiltonian path.

## 4. Why the exact 19↔23 edge cannot take the converse shortcut

On the [previous arc reversal](../moore_split_quaternion_chanpak_packing_20261201/README.md), both tournaments have nine odd cycles individually, and the disjoint-pair count changes from 0 to 1. So 21 is the perfectly legal **arithmetic midpoint**, but an ordinary pack would require $|O|=1$, forbidden by the free ordering swap. A formal relaxation to half-integral pack weights can place it there, but that relaxation does not describe actual tournaments.

There's a stronger metagraph constraint: **neither 19 nor 23 has any self-converse realization**, even with more vertices. Both are prime, so a tournament with either count has one nontrivial strong component, and [Busch's bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) plus the checked small spectrum forces its size to be six. Self-converseness would descend to that unique component. Every self-converse tournament has an involutive anti-automorphism: its automorphism group has odd order (an order-two automorphism would reverse an arc on a transposed pair), so an odd power of any anti-automorphism is an anti-involution. On an even vertex set it has no fixed vertices, since it has at most one and the number of fixed vertices is even. Therefore its odd cycles come in exchanged pairs, and $H\equiv1\bmod4$ by the packing formula. But both proposed counts are $3\bmod4$. Their metagraph fibres therefore have **no blue slots**. This separates three mechanisms: a literal jump in black presentations, a crossed trace where half weighting is genuine, and a full Hamiltonian count for which half weighting is impossible.
