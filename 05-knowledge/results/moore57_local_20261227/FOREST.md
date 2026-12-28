# A four-path detects the difference between the two roots

**PROVED, conditional on a degree-57 Moore graph.** The adjacency of the four-vertex path has $-8$ as an eigenvalue modulo 71. Replacing the path by the four-vertex star removes this eigenvalue. In the graph problem this gives a simultaneous test on all 56 positions of any ordered four-branch chain. Combining such chains produces precisely a fifth-step sign change. The results below separate a local obstruction from the need to find a global completion.

## Reading the two roots on a path

Let $G$ be the full adjacency over $\mathbb F_{71}$. The [coordinates](../moore57_exact_20261227/ROOTS.md) $U=54G+62I$ on the two nonconstant eigenspaces send $7,-8$ to $14,56$. For $P_n$ let $p_n(x)=\det(xI-A(P_n))$. The recurrence $p_{n+1}=xp_n-p_{n-1}$ starts at $1,x$, by deleting the endpoint. Hence the exact zero sets modulo 71 are

| $x$ | $p_n(x)=0$ exactly when |
|---|---|
| $14$ | $7\mid n+1$ |
| $56$ | $35\mid n+1$ |
| $7$ | $35\mid n+1$ |
| $-8$ | $5\mid n+1$ |

The [checker](check_forest.py) finds the first zero in each row. There the preceding value is $1$ or $-1$, so the recurrence restarts up to sign. In particular $P_6$ is singular for the **raw** parameter 14. In the **graph** the shorter selector is $P_4$ at $-8$. Substitution directly at 14 or 56 in the adjacency determinant would change the test.

Take four distinct branches $a,b,c,d$ and align their slots along the three prescribed matchings $ab,bc,cd$. Each column is an induced path by girth. Put $w=(1,-8,-8,1)^t$. Then $A(P_4)w=-8w$ modulo 71. Define $W$ with 56 columns, placing $w$ on each path separately and zero elsewhere. The exterior of an individual path includes the other 55 paths. For its column, $(G+8I)w$ vanishes on the path and reads $+1$ on 110 outside vertices, $-8$ on 110, and $2$ on one. Indeed only the two endpoints can have a common outside neighbor and they do, by diameter two.

For a function $f$ on vertices, read the weighted neighbor sums **outside each individual path**, using that path's four weights. The output is $W^t(G+8I)f$. In particular

$$
                    f\in E_{56}\ \Longrightarrow\ 0,\qquad
                    f\in E_{14}\ \Longrightarrow\ 15W^tf .
$$

**All 56 entries on the right are independently prescribable.** To prove this, suppose $Wz$ is orthogonal to the full $7$-eigenspace. The Moore equation splits the full space orthogonally into constants and the $7,-8$ spaces, since $3250\ne0$ in the field and the roots are distinct. Thus $(G+8I)Wz$ is constant. It is zero at the root. On branch $b$ the internal path contributions cancel, leaving precisely the permutation of $z$ from the unused matching $bd$. Hence $z=0$. This is a physical readout at **all 56** slots without requiring unrestricted interpolation on all 224 marked vertices.

The analogous $W^t$ alone is also onto on the full $-8$ space. Orthogonality would give $(G-7I)Wz=0$ by the same root argument. At $b$ this says the matching permutation sends $z$ to $15(-8)z=22z$. But 22 has order 70 and a permutation on 56 letters has no cycle of length divisible by 70. Again $z=0$. Consequently for either eigenspace the prescribed vectors can also be taken in branch contrasts for every mean-zero output. Indeed the full eigenspace splits into the leaf contrasts and the tree plus branch constants, and the latter contribute constant outputs. This gives 55 independent scalar tests in the contrast formulation.

An attempted local change from root 14 to 56 that keeps those weighted boundary sums unchanged therefore requires **all** 56 sums to vanish, or 55 independent constraints on contrasts. A replacement of $P_4$ by $S_4=K_{1,3}$ gives $\det(xI-A(S_4))=x^4-3x^2=p_4(x)-1$, a unit at $-8$. The path test depends on the shape.

## A fifth-step sign and the fifth branch

Suppose values $f$ on the four branches satisfy $W^tf=0$ for every ordering. Along any repeated quadrilateral of branch labels the transported values satisfy
$$
 f_{i+3}-8f_{i+2}-8f_{i+1}+f_i=0,\qquad
 (t+1)(t-14)(t-66)=t^3-8t^2-8t+1
$$
over $\mathbb F_{71}$. The three roots have fifth power $-1$. In particular $f_{i+5}=-f_i$. The two nonalternating modes have order 10, so a matching return orbit of length $l$ can support them only if $5\mid l$, since the full walk closes after $4l$ steps. This tests actual cycles of nonlinear return permutations.

On **five or more branches** the common kernel of the scans on every ordered four-branch path consists exactly of alternating signs on bipartite components of the induced leaf graph, with a free scalar on each such component. To compare any two neighbors of a vertex $x$, start a path with either of them and continue from $x$ through two other branches avoiding both choices. Subtraction equates the two values. Thus values are constant along even walks, and substituting a pattern $A,B,A,B$ gives $-7(A+B)=0$. The converse follows by substitution. On all 57 branches there is no such component. Over the reals the leaf adjacency acts by $J_{57}-I$ on branch constants and has eigenvalues $7,-8$ on contrasts. A 56-regular bipartite component would require eigenvalue $-56$.

These simultaneous constraints apply when the **same function** must pass all the tests. A global Moore graph need not implement a boundary-preserving exchange. No contradiction to existence follows from the root names alone.

## Square-sum repair, determinant and contraction

Write $Q(S)$ for the simple graph with $x+y$ square on a set of positive integers $S$. The [original blocks](../session147_square_sum_20261103/tripartitions/RESULTS.md) use $S=[12]\cup\{16,17,18\}$. The paths of $Q([12])$ have sizes 3, 4, 5. Adding 16 at 9, 17 at 8 and 18 at 7 gives $Y_5,P_4,P_6$, where $Y_5$ is the star with one edge subdivided. In particular the original forest has **twelve edges**. Use the repair $11\mapsto21$ on the middle block $12-4-5-11$. Now $4$ is the center of $S_4$.

In fact these are all the single-endpoint substitutions above 18 preserving the other two components and making the middle block a star.

* Replace 11 by $k^2-4$ with $k=5$ or $k\ge7$.
* Replace 12 by $k^2-5$ with $k\ge7$.

Only the opposite internal vertex can become the new center. For $k\ge7$ all offsets from its value lie strictly between the two neighboring square gaps. For $k=5,6$ the unwanted contacts are $20+16=36$, $31+18=49$, $32+17=49$. Thus 21 is the first such repair.

For a forest with Laplacian $L$ set $D_F(t)=\det(I+tL)$. Longer permutation cycles would be graph cycles, so
$$
 D_F(t)=\sum_{M\text{ matching}}(-t^2)^{|M|}
                   \prod_{v\notin V(M)}(1+t\deg v).
$$
In particular
$$
 D_{P_4}(t)-D_{S_4}(t)=t^2,\qquad
 D_{\rm old}(t)-D_{\rm new}(t)=t^2 D_{P_6}(t)D_{Y_5}(t).
$$
The exact contraction underlying leaf elimination can be realized simultaneously on all directed edges. For $t>0$, let
$$
 (T r)_{u\to v}=\left(1+t\deg u-t^2\sum_{w\sim u,\ w\ne v} r_{w\to u}\right)^{-1}.
$$
The box $0\le r\le1/(1+t)$ is invariant. The derivative bound per input is $(t/(1+t))^2$. On the subcubic examples at $t=1$ this gives a sup-norm contraction factor at most $1/2$. More generally the dependencies are nonbacktracking walks on a forest. Their graph is acyclic. Give coordinate $i$ weight $C^{h_i}$ with $h_i$ the longest dependency chain ending there. In the norm $\max_i|r_i|/C^{h_i}$ the Lipschitz bound is $(\Delta-1)(t/(1+t))^2/C$, arbitrarily small by increasing $C$ for $\Delta\ge1$. Iteration even stabilizes in finitely many rounds. These reciprocals are exactly the inverse pivots when eliminating from the leaves to a parent. The root uses the same formula with all neighbors included. Multiplying the pivots gives the determinant.

A feedback loop is precisely the missing feature in this explanation. The determinant expansion changes on cycles, and an arbitrary cyclic system need not admit these decreasing weights. In [matching reconstruction](../moore57_exact_20261227/COUNT.md) the analogous elementary fact is that two distinct perfect matchings would give an alternating cycle. A forest of candidate edges always decides the matching by leaf forcing or an isolated-vertex contradiction.

## What entropy can mean on the twelve edges

The complex $\mathcal C_F$ is not specified in the question. Here is an explicit interpretation. Use the line graph of $F$ as a one-dimensional complex, leaving each triangle unfilled. Give its $m$ vertices (the edges of $F$) independent uniform letters of $\mathbb F_p$. For a **subcubic** forest observe these letters modulo the span of the three-edge indicator vectors at the branching vertices. These vectors are independent by removing an outermost branching vertex successively. The triangles generate the cycle space, since the line graph is a tree of cliques in each component. Choose a cyclic orientation on each triangle and send that basis to the indicators.

For forests without isolated vertices and with $c$ components, the dimension of this cycle space is
$$
 b=\operatorname{rank} H^1(\mathcal C_F)
 =\sum_v\binom{\deg v}2-m+c=\sum_v\binom{\deg v-1}2.
$$
The number $m_2$ of disjoint edge pairs is $\binom m2-m+c-b$. Thus for the two 15-vertex forests the entropy of the specified quotient is
$$
 S(F)=(12-b)\log_2p=(m_2-45)\log_2p.
$$
It changes from $11\log_2p$ to $10\log_2p$ because $m_2$ falls from 56 to 55. The raw square-sum forest on 12 vertices instead has nine edges and $b=0$. Using $F$ itself or filling the line-graph triangles gives zero first cohomology in both examples.

## The three prime blocks and the arithmetic record

The [sporadic group orders](https://encyclopediaofmath.org/wiki/Sporadic_simple_group) give the [Ogg prime partition](../monster_levels_square_sum_7_21_20261022.md) into six shared core primes, five other shared primes and four Monster-only primes. On the six base labels $\{4,2,5,3,7,13\}=\{1+d:d\mid12\}$, the [valuation map](../monster_divisor_torsion_thresholds_20261129/README.md) for the bare order ratio gives a five-cycle and an incoming arrow. For the centralizer normalization $|M|/(2|B|)$ the arrows are
$$
                   13\to2\leftrightarrow4\leftarrow7\leftarrow3\leftarrow5 .
$$
After identifying the reciprocal edges this is exactly $P_6$. It becomes the block $10-6-3-1-8-17$ in that order, up to reversal. Keeping the two arrows separately would retain a directed cycle. The [prime square-sum graph itself](../session32_square_monster_20261023/PRIME_BLOCK_CARDINALITY_HOSTILE.md) fails to give the three indicated shapes. The remaining group block sizes alone cannot choose between $P_4$ and $S_4$.

Write $D_F=D_F(1)$. The [Fibonacci determinant](../session32_square_monster_20261023/CAT_MAP_PATH_FORESTS.md) gives $D_{P_j}=F_{2j}$, so
$$
 D_{Q([12])}=8\cdot21\cdot55=9240,\qquad
 \tau(12)D_{Q([12])}=55440=11\cdot5040 .
$$
In increasing order 5040 and 55440 are the eighth and ninth [superior highly composite numbers](https://oeis.org/A002201) when excluding 1. The [integer check](check_forest.py) separates the first nine marginal gains $\log_p((a+1)/a)$ for inserting the $a$th copy of $p$. Their order is $2,3,2,5,2,3,7,2,11$. The ordinary highly composite ranks including 1 are 19 and 28. The new prime 11 raises the sum of the distinct prime divisors from 17 to the perfect number 28 and doubles the divisor count from 60 to 120. The superabundant ranks are 19 and **24**.

The two larger forests give
$$
 D_{\rm old}=144\cdot52\cdot21=157248,\qquad
 D_{\rm new}=144\cdot52\cdot20=149760.
$$
The least multiple of the original determinant that is highly composite, and also the least that is superabundant, is
$$
                55D_{\rm old}=8648640,\qquad 55=D_{P_5}.
$$
Indeed $D_{\rm old}=2^6 3^3\cdot7\cdot13$ forces both missing primes 5 and 11 on any record. The resulting least candidate attains both records. The repair changes the 2-adic valuation from 6 to 8. For both record sequences its first multiple occurs **exactly at the first multiple of 256**.

| Required divisor | First highly composite multiple (rank) | First superabundant multiple (rank) |
|---|---:|---:|
| Original | 8648640 (47) | 8648640 (37) |
| Repaired | 8995104518400 (105) | 24259796886124800 (98) |

The [omitted record](../prime19_record_phase_20261205/README.md) $N=293318625600$ is highly composite of rank 91 with $\tau(N)=5040$. It contains $D_{\rm old}$ and only one quarter of $D_{\rm new}$ in the sense $\gcd(N,D_{\rm new})=D_{\rm new}/4$. It is **not superabundant**. The smaller 160626866400 already has larger $\sigma(n)/n$.

**FINITE-EXACT.** For the record comparisons it suffices to test nonincreasing exponents on consecutive primes. Putting the larger exponent on the smaller prime decreases the integer, preserves $\tau$ and raises $\sigma(n)/n$ by the decreasing prime dependence of the marginal ratio $1+1/(p+\cdots+p^a)$. The [output](check_forest.out) covers 19,876 such profiles through the last table entry, including 1. Run `python3 -B check_forest.py | diff -u check_forest.out -` here. These arithmetic consequences concern the determinant and its multiples. They supply no extra group action on an unknown Moore graph.
