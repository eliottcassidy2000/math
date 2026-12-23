# The triangular contact lattice has a single obstruction of order six or twelve

**PROVED.** Fix $n\ge5$ labelled old vertices. Consider **all** tournaments on them and the response when a new vertex beats exactly the set $S$,
$$F_T(S)=\frac{H(T+v_S)-1}{2}.$$
Here $H$ counts ordinary directed Hamilton paths. The differences of these integer quadratics generate a lattice with **cyclic quotient of order 6 for odd $n$ and 12 for even $n$** in the ambient integer quadratic lattice with $F(\varnothing)=F(V)$. The same lattice is generated using only one-arc flips out of labelled transitive orders. The greatest span those flips must be allowed to occupy, counting both endpoints, is exactly the largest odd integer $\le n$.

This is an integral sharpening of the [real span and affine hull](../05-knowledge/results/chanpak_continuation_observability_20261123/README.md). The [triangular walk](chan-pak-figurate-operations-and-moore-transition.md) interpolates the ambient lattice unimodularly. Thus the result applies directly to those measurement lists. Signed linear combinations of physical differences are allowed here. The result alone does not turn those combinations into a path through realizable responses.

## The two meanings of the operations

In [HYP-3723](../05-knowledge/hypotheses/HYP-3723-functional-decomposition-modulus-is-twice-the-staircase.md), $f(n)$ selects the odd member of $n,n+1$ and $g(n)$ halves the even member. The common simplex and polygonal sequence is the actual rank
$$f(n)g(n)=n+\binom n2=\binom{n+1}2.$$
The [binary absorption and carry variants](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) answer different questions. For actual contact coordinates, joining $a$ and $b$ names takes the sum of the two triangular inventories, adds the $ab$ cross terms and admits $2^{ab}$ settings of the cross arcs. To transfer integer information one must retain the residue of a further scalar. At $n=5$, the $5\cdot3=15$ measurements have a defect visible on Petersen pentagons.

Use the [weighted contact formula](../05-knowledge/results/chanpak_all_contact_cut_response_and_no_induced_plus_two_20261209.md) in the normalization
$$ F_T(S)=p+\sum_i a_i x_i-\sum_{i<j}w_{ij}x_i x_j,
\qquad p=(H(T)-1)/2,\quad x_i=[i\in S]. $$
Thus $\sum_i a_i=\sum_{i<j}w_{ij}=W$. Each $w_{ij}$ is half the number of two-path covers with that unordered terminal pair, assigning the end of the first path and start of the second. If $Q$ counts all ordered two-path covers including empty parts, then $R=Q/2=H+W$. See [THM-4184, path-cover parity and cocycle](../01-canon/theorems/THM-4184-path-cover-parity-ordinal-cocycle-and-lollipop-positivity.md) and [THM-5127, mod-four vertex cube](../01-canon/theorems/THM-5127-heat-flow-reading-of-the-w-polynomial-tilted-ensemble-mean-and-the-mod-four-quadratic-form-law-of-a-vertex-cube.md).

## A positive integer with the exact missing modulus

Let $b$ be the largest odd integer $\le n$, $\lambda=n-b+1$, and $D=3\cdot2^\lambda$. Put
$$ K(T)=\frac{2^{n-1}+2^{n-2}p-R}{D}. $$
Every nonempty packing of disjoint directed odd cycles with $c$ cycles using $v$ vertices contributes
$$ 2^{n-v+2c-1-\lambda}\frac{4^{(v-c-2)/2}-1}{3} $$
to $K$. Indeed [THM-002, odd-cycle collections](../01-canon/theorems/THM-002-ocf.md) gives its contribution $2^{c-1}$ to $p$. The cycles and $n-v$ uncovered vertices can be assigned independently to the two slots, giving contribution $2^{n-v+2c-1}$ to $R$. The empty packing pays the constant $2^{n-1}$. Subtract to obtain the formula. The exponent of two is nonnegative by $v\equiv c\bmod2$, and the final factor is the [alternating Nim word](chan-pak-nim-23-and-the-exact-target.md), including zero when $v-c=2$.

In particular the only invisible nonempty packing is one triangle. For odd $n$,
$$K(T)\equiv C_n(T)\pmod4,$$
where $C_j$ counts directed $j$-cycles up to rotation. For even $n$,
$$K(T)\equiv C_{n-1}(T)+2C^{(2)}_n(T)\pmod4,$$
where the second count is the number of unordered pairs of disjoint odd cycles spanning the board. These are exactly the terms of exponent zero or one.

At five names $K=C_5$ exactly. Each undirected pentagon of $K_5$ picks five pair vertices in the Petersen graph $KG(5,2)$ inducing a pentagon by disjointness. Conversely in a Petersen pentagon each chosen pair meets exactly two others. Their five-edge graph on the original names must itself be a pentagon. Indeed, if three edges met at one vertex their line graph would contain a triangle, and with maximum degree two the two-intersections condition forces a cycle. Hence $K$ counts precisely those Petersen pentagons whose five original comparisons run cyclically. At six names it counts 5-cycles plus twice the disjoint triangle pairs.

## All other directions are integrally free

Write $\rho_i=\sum_{j\ne i}w_{ij}$ and $b_i=\rho_i-a_i$. On a transitive order the contact weights at distance $d$ are 1 at $d=1$ and $2^{d-2}$ for $d\ge2$. Hence $a_i=2^{n-i-1}$ except $a_n=0$, and $b_i=a_{n+1-i}$. We first prove that differences of relabelled transitive orders generate **every** ambient vector with $p=W=0$.

* A transposition of two names produces the corresponding coordinate difference in $(a,b)$ with coefficients given by the differences at their two positions. The first pair of neighboring positions, the last pair, and the second pair give vectors, up to sign, $(2^{n-3},-1),(1,-2^{n-3}),(2^{n-4},-1)$. Their two-by-two minors include a power of two and an odd number. Thus their integral span is $\mathbb Z^2$, independently for every named pair. This generates both zero-sum vertex arrays.
* The remaining edge array has all row sums zero. Applying $(1-(12))(1-(34))$ at four consecutive positions of the transitive order isolates the alternating rectangle between $\{1,2\}$ and $\{3,4\}$ with unit coefficient $1-2-1+1=-1$ and kills both vertex arrays. Relabelling supplies all such rectangles. To see integral generation, fix anchors 1 and 2 and use a rectangle through these anchors to kill each edge away from them. The remaining weights $w_{1i}=-w_{2i}$ for $i\ge3$ sum to zero and $w_{12}=0$. Rectangles between the two anchors and pairs of remaining names now clear everything.

Each relabelling difference telescopes through swaps of neighbors in the transitive order, each one a physical arc reversal. Thus the only remaining coordinates to generate are $p,W$, equivalently $p,R-1$.

## Shortest spans, and a genuine obstruction at 23

A flip spanning three consecutive names gives $\Delta p=1$ and $\Delta K=0$. A flip spanning five gives $\Delta K=2^{b-5}$, since it produces exactly one 5-cycle and all its cycles share the reversed edge. A flip spanning $b$ gives odd $\Delta K$ since its unique longest cycle has length $b$. These two last changes have gcd one. Together with the transpositions this proves the claimed cyclic quotient, because the linear part of $D K$ has coefficient $-1$ at $W$.

More precisely, permitting only flips spanning at most $s$ names, $5\le s\le n$, gives cyclic index $3\cdot2^{n-t+1}$ where $t$ is the largest odd integer $\le s$. Every new cycle uses the reversed arc and lies within its interval, so the divisibility follows from the packing formula with $t$ in place of $b$. The same proof with spans 3, 5 and $t$ gives equality. For $s<5$ the scalar $K$ stays zero on the generators.

Finally ask for a **uniform** $+2$ step at all newcomer placements. Such a step keeps $a,w$ fixed and raises $p$ by one, so $DK$ changes by $2^{n-2}-2$. On odd orders this passes the lattice test. On even orders only shifts of $p$ by a multiple of six pass. Thus a step $23\to25$ preserving every contact gain is impossible at every even order, even if arbitrary old arcs are edited. At odd orders the lattice permits the step, leaving its physical realization undecided. On even orders any unit step in $p$ forces $\Delta W\equiv2\bmod12$. Since $W$ sums the singleton gains after dividing by two, even singleton probes cannot all stay unchanged. At six names the possible $W$ for 23 are 113 and 125, whereas for 25 there is only 127. The familiar $113\to127$ occurs in a **single physical flip**. Use the transitive order $0,1,2,3,4,5$ and reverse pairs $(0,1),(0,5),(1,3)$ to obtain $(H,W)=(23,113)$. Reverse $(0,4)$ as well to get $(25,127)$. The numbers count half the aggregate singleton gains here. This does not invoke any law of prime gaps.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_triangular_lattice.py` for all labelled parents at orders five and six, and all allowed span bounds through order eight on a generating family of flips.
