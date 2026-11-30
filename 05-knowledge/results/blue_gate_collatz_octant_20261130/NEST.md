# Every order of interaction is positive on nested arc reversals

**PROVED.** Fix any nonempty set of properly nested, endpoint-disjoint free arcs of the ascending transitive tournament. Reverse an arbitrary subset. The resulting Hamilton-path count is a multilinear polynomial in the reversal bits whose coefficient on every monomial of degree \(k\ge1\) is a positive multiple of \(2^k\). Every mixed difference of \(k\) distinct reversals is consequently positive at every setting of the other nested arcs. The lower bound \(2^k\) is sharp simultaneously as a top-order coefficient for each \(k\).

Each collision fibre of the [reflected products](WILD.md) gives precisely this geometry: its endpoints have fixed sum and its distinct chords are nested. For every \(k\) there is an odd prime-square table containing \(k\) indistinguishable mirror-fixed tiles whose independent switches give \(2^k\) nonisomorphic self-converse tournaments. The positive mixed differences obstruct an additive gain-two cube in this family at every rank at least two. They describe cube faces in the marked free-arc chart. Each individual physical switch reverses one arc; a native metagraph step complements all free arcs of a chosen path. [Earlier cube compatibility question](../nine_wedge_cube_e61_20261129/README.md) · [Native gate](../metagraph_gate_journey_exponential_shell_20261130/README.md)

## Central differences compute the exact coefficients

Take \(k\) arcs, written outermost to innermost as intervals \([l_j,r_j]\) with
\[
 l_1<l_2<\cdots<l_k<r_k<\cdots<r_2<r_1,\qquad r_k-l_k\ge2.
\]
For \(j<k\), set \(c_j=(l_{j+1}-l_j-1)+(r_j-r_{j+1}-1)\). Set \(c_k=r_k-l_k-1\). These count unmarked vertices covered by exactly \(j\) intervals. Put \(w_j=c_j+1\) for \(j<k\), and \(w_k=c_k\). Every \(w_j\ge1\). Define
\[
 F_{k+1}(x)=1,\qquad
 F_j(x)=(x+1)^{w_j}F_{j+1}(x+1)-(x-1)^{w_j}F_{j+1}(x-1).
\]
Then the coefficient involving all \(k\) bits is exactly \(F_1(1)\). For any subfamily use the same formula on its intervals alone. The count for a choice of reversed arcs is one plus the sum of the coefficients of all its nonempty subfamilies.

**Proof.** The full coefficient is the alternating sum of counts over the cube. A permutation can contribute only if the endpoints of every marked arc are consecutive in it, since otherwise toggling that unused pair cancels its two occurrences in the sum. Contract each pair to a block. Give a backward block sign \(+1\) and a forward block sign \(-1\); the product of these signs is the sign of the permutation's contribution. Every connector between different blocks or free vertices must ascend.

First omit all unmarked vertices and specify the orientations of the \(k\) blocks. Build a permitted block ordering from the outermost pair inward. A forward outer block cannot be adjacent to a more deeply nested block: its start lies below both endpoints of the inner block, and its end lies above both. A backward outer block admits either adjacency with any deeper block. Deleting the deepest block preserves legality of the remaining block order, since any newly adjacent pair that flanked it had backward orientations. Consequently the next inner block can go into precisely the gaps having no adjacent forward block, in either orientation. A forward block excludes both of its incident gaps, including exterior gaps, and two forward blocks cannot be consecutive. With \(j\) blocks placed, signs \(\epsilon_1,\dots,\epsilon_j\), and \(f_j\) forward, the number of choices is
\[
               j+1-2f_j=1+\sum_{i=1}^j\epsilon_i .
\]
For \(j=0\) there is one gap. The choices multiply successively.

Now restore the unmarked vertices. A vertex \(v\) may enter any connector crossing its value upward, with exterior sentinels \(-\infty,+\infty\). The net crossing number through \(v\) from the first sentinel to the last is one. Every rewritten block covering \(v\) crosses it with sign \(-\epsilon_i\), and all connectors ascend. Hence the number of possible connectors is \(1+\sum_{i\le j}\epsilon_i\) when \(v\) lies inside exactly \(j\) blocks. Each free vertex makes its choice independently, and the order inside each gap is forced. Exterior vertices have one choice. Combining the inner insertions with the \(c_j\) free-vertex choices gives a factor \((1+\sum_{i\le j}\epsilon_i)^{w_j}\) for each \(j\). The signed sum over the next orientation is the displayed central-difference recursion. A prefix reaching zero contributes zero since its exponent is positive.

On a monomial \(x^h\), \((x+1)^h-(x-1)^h=2\sum_{d\text{ odd}}\binom hd x^{h-d}\), where only \(1\le d\le h\) occur. Each recursion thus produces a nonzero polynomial with nonnegative coefficients, all multiples of an additional factor two. Since \(F_j(1)=2^{w_j}F_{j+1}(2)\ge2F_{j+1}(1)\), the lower bound is strict if any \(w_j>1\). If all \(w_j=1\) the polynomials are constants at each stage and give \(2^k\). This happens for consecutive nested pairs surrounding just one free middle vertex. Applying the positive coefficient formula to the unfixed bits proves the claim for every face. The free-arc hypothesis matters: innermost consecutive labels would give \(w_k=0\).

For three concentric intervals whose left endpoints advance by \(d_1,d_2\) and whose innermost span is \(V\), the third coefficient takes the explicit form
\[
 2^{2d_1-1}\Bigl[3^{2d_2-1}\bigl(4^{V-1}-2^{V-1}\bigr)-2^{V-1}\Bigr].
\]
The bases two, three and four count available gaps after successive pair insertions. The recursion applies even when the left and right gaps between successive intervals are unequal.

## Branching intervals, arbitrary module fillings, and the only unit edge

**PROVED.** Allow any matching of free arcs whose intervals are pairwise disjoint or nested on a transitive order. Each unmarked vertex may even be replaced by an arbitrary nonempty tournament, inheriting its external contacts. Every mixed coefficient of $k$ distinct reversal bits, including every mixed difference in the presence of already reversed matching arcs, is again a positive multiple of $2^k$. After $r$ arcs have been reversed, the corner has at least $3^r$ Hamilton paths and each further reversal adds at least $2\cdot3^r$. The bounds are simultaneously sharp when the arcs are disjoint and each encloses just one vertex.

Here the [previous square-ear operator](../chanpak_arc_fiber_grammar_20261122/SQUARE-EARS.md) supplies a second proof of the chain case and treats the entire containment forest. Write $Q_x(T)$ for the slot polynomial whose value at a positive integer $x$ counts ordered covers by $x$ directed paths, empty slots allowed. In particular $Q_1=H$ and the singleton polynomial is $x$. For any nonempty tournament the polynomial has nonnegative integer monomial coefficients, positive degree, and zero constant term: an odd-cycle packing with $c$ components using $v$ vertices in an $n$-vertex tournament contributes $2^c x^{n-v+c}$, choosing a slot for each cycle and uncovered vertex independently. [Odd-cycle packing and the two-slot specialization](../chanpak_berggren_divisor_twins_20261123/SQUARE-GAP-LIFT.md)

For an ordered join the slot polynomials multiply. For a left endpoint, its interior of polynomial $f(x)$, and a right endpoint, the difference made by reversing the endpoint arc is $x[f(x+1)-f(x-1)]$. Indeed covers using the reversed pair consecutively give two independent slots from the distinguished slot, while the old forward pair occupies its entire slot. There are $x$ choices of that distinguished slot. With the arc forward the polynomial is $x^2f(x)$.

To compute the full mixed coefficient, multiply the child polynomials and the uncovered module polynomials in each interval, then apply $f\mapsto x[f(x+1)-f(x-1)]$ at its reversed edge. Multiply again across the root intervals. At an innermost interval there is at least one intervening vertex by the free-arc hypothesis. Each product and central difference thus retains positive degree and nonnegative coefficients, and each central difference supplies a factor of two. This gives the $2^k$ bound on the coefficient evaluated at one. To compute a subfamily coefficient, parse just its arcs as variable and leave all other arcs forward. Evaluating other bits at one adds positive coefficients. Summing the bounds over the $2^r$ subsets of the previously flipped arcs gives $3^r$ for the corner and $2\cdot3^r$ for its next increment.

In particular, the **only** edge of absolute gain two in the whole family is $1\leftrightarrow3$. With a previous reversal the increment is at least six. With no previous reversal, the gain is $Q_2(I)H(E)$ where $I$ is the nonempty interior and $E$ is the ordered join of exterior vertices and their fillings, allowing an empty exterior. Every subset of the interior and its complement admit paths, so $Q_2(I)\ge 2^{|I|}$. Equality at gain two therefore requires one interior vertex and $H(E)=1$, i.e. a transitive exterior. Conversely these data give the stated edge. This is an all-size obstruction to obtaining larger unit flips by refining a laminar matching with arbitrary tournament fillers. Crossing arcs already change the conclusion at order four. The arcs $(0,2)$ and $(1,3)$ give the square $1,3,3,5$ with zero mixed response.

## What the score sequence remembers

Let \(D_S(z)=\sum_v z^{\deg^+(v)}\) after reversing \(S\). The intervals have disjoint endpoints, so
\[
 \frac{D_S(z)-D_{\varnothing}(z)}{1-z}
       =\sum_{(i,j)\in S}\bigl(z^{n-2-i}-z^{n-1-j}\bigr)
\]
on the fixed labels \(0,\dots,n-1\). All positive monomials have distinct exponents, strictly above all negative exponents because the innermost interval has length at least two. The positive monomials recover the left endpoints and hence the subset \(S\) in the given cube. Thus all corners are ordinarily nonisomorphic.

To keep all these corners self-converse, choose a prime \(p\ge4k-1\) and use \(q=p^2=2m+1\). On the central tile line \(a+b=m+1\), the square-zero signature contains \(\lfloor(p+1)/4\rfloor\) tiles, all with \(p\mid b-a\). Any \(k\) of them give such a cube on \(m+2\) vertices. Reflection of the ascending vertex order is an anti-automorphism after every chosen subset of reversals. The abstract score polynomial distinguishes their ordinary classes even though any Boolean function solely of the two product readings must switch the whole fibre together.

## The first triple and the first blue triple

**FINITE-EXACT.** Scanning every wedge for odd moduli \(3\le q\le105\) shows that the smallest triple fibre is at **75**, and the smallest triple on the fixed blue line is at **105**. At 49 the largest fibre has size two, in agreement with the prime-square formula. At 81 the triple \((1,37),(10,28),(19,19)\) has third coefficient 33,853,318,627,328.

At 75 the three tiles \((1,36),(6,31),(16,21)\) and their mirrors give the two triple fibres. On 39 vertices put bit zero on the outer arc, bit one on the middle and bit two on the inner. The eight ordinary counts are

| Mask | Hamilton paths |
|---:|---:|
| 0 | 1 |
| 1 | 68,719,476,737 |
| 2 | 67,108,865 |
| 3 | 1,301,504,090,689,537 |
| 4 | 65 |
| 5 | 459,561,500,737 |
| 6 | 448,790,593 |
| 7 | 3,701,249,290,653,761 |

The third coefficient is **2,399,353,976,258,560**. At \(105=3\cdot5\cdot7\), the two central triples have signatures \((45,45)\) and \((72,72)\). Their differences \(b-a\) are respectively \(47,37,23\) and \(41,29,1\), representing distinct small roots of the same square modulo 105 (4 or 1 respectively). Their third coefficients are **229,766,145,303,523,882,958,848** and **187,406,683,791,032,320**. Here the three independently reversed arcs and all eight boards are reflection-fixed.

[Reproduction](NEST.py) uses subset path dynamic programming on every properly nested free family through order nine, and an independent count for the displayed large cubes. The latter enumerates the permutations of the marked endpoints. Every descending endpoint gap must itself be a reversed arc. A forward gap whose endpoints form a reversed arc must receive at least one unmarked vertex. Inclusion-exclusion on these required nonempty gaps counts the independent choices of which ascending gap receives each unmarked vertex. Run `python3 -B NEST.py` from this directory.
