# Two spanning paths recover one relative arrow

Sources in the project: [the derived tetrahedral seam and switch mean](../derived_tournament_reciprocity_20261205/README.md), [conditioned entropy and comparison graphs](../chanpak_absolute_entropy_27_31_33/GEOMETRY.md), [circulation and flat Kähler geometry](../tournament_kahler_circulation_and_set_mapping_20261202/README.md), and [the four-sphere reading](../four_sphere_j36_ramification_20261205/README.md). The finite [replay](replay.js) checks all source-normalized labeled boards through order five.

## 1. Keep the second moment indexed by the paths

Write $a_{uv}=+1$ for $u\to v$, $-1$ otherwise. A cut gauge $g$ is a vector of vertex signs modulo global negation, with $a^g_{uv}=g_u a_{uv}g_v$. The $M=2^{n-1}$ gauges form a torsor if the initial representative is not chosen. For an ordered spanning path $P$, write $F_P(g)$ for the indicator that every successive arc agrees with its order. Its support is exactly one gauge because a spanning path is a tree. Thus $H_g=\sum_P F_P(g)$ has mean $n!/M$.

Now fix a root $r$ and two other vertices $u,v$. Give the remaining vertices any fixed order $L$, and take the spanning paths
$$P=(r,u,v,L),\qquad Q=(u,r,v,L).$$
Let $e_u$ denote switching the sign at $u$ only. Then
$$M\,\mathbb E_g[F_P(g)F_Q(g+e_u)]=\frac{1+a_{ru}a_{uv}a_{rv}}2.$$
The exact covariance adds the common centering term $-1/M^2$ to the unscaled moment. Proof: in the unique gauge repairing $P$, shifting by $e_u$ repairs the reversed first arc of $Q$, the common tail stays repaired, and the sole remaining test is the absent edge $rv$. Its switched sign before or after shifting at $u$ is $a_{rv}a_{ru}a_{uv}$. Equivalently the formula holds in every cut chart and reads exactly the arrow $u\to v$ when the unique source gauge at $r$ is used.

The $\binom{n-1}{2}$ such readings recover the whole switching class, exactly and with no smaller number of binary queries possible, even adaptively, by counting the free root-source arrows. This is a query-count result, **not** a sampling or computational advantage over reading known arcs; under uniform random switches a positive event has probability $1/M$. Given an already fixed Hamiltonian presentation, the recovered switching class determines its unique representative having that path, therefore its absolute path count. Without a gauge convention, cut-invariant data need not determine the original count. In the root chart a flip of a nonroot edge changes exactly one observable bit; flipping a root edge changes all $n-2$ bits incident to that endpoint in the chart. This makes the local/global distinction exact.

## 2. Unshifted cycle packets recover almost as much, with a sharp parity boundary

Take a directed cyclic *order* $C$ on all vertices (not necessarily itself present in $T$). Let $K_C(g)$ count the $n$ spanning paths obtained by cutting $C$ once, and $s_C=\prod_{uv\in C}a_{uv}$ in the directed order. Its mean is $n/M$ regardless of the board. If $s_C=1$, all cuts repair at the same gauge. If $s_C=-1$, no two cuts repair at the same gauge: two distinct cuts together require every arc on $C$, whose gauge obstruction is its sign product. Therefore
$$M\,\mathbb E_g K_C(g)^2 =
 \begin{cases}n^2&s_C=1,\\n&s_C=-1.\end{cases}$$
After multiplying each cut-path indicator by $\sqrt M$, the Gram matrix of a packet is all ones or the identity. The same combinatorial circle thus gives either one common unit vector or $n$ orthogonal unit vectors, with distances $0$ or $\sqrt 2$. This relational Hilbert geometry is not the earlier half-radius chord sphere or the flat Kähler form. It records which readings coexist, not an assumed ambient metric. Once the shifted reading reconstructs the root-source chart, one can form the earlier circulation/Kähler geometry on **that marked representative**, not claim it was already invariant under cut switching.

These unshifted packet moments determine switching exactly for odd $n$, and exactly switching plus converse for even $n$. To see this, let $x_{uv}$ record the edge changes between two boards with all the same packet moments. The sum of $x$ over any Hamiltonian cycle is zero. Comparing the cyclic orders with consecutive block $a,b,c,d$ and $a,c,b,d$ gives
$$x_{ab}+x_{cd}+x_{ac}+x_{bd}=0.$$
Normalize the difference at $a=r$. Then $x_{cd}=x_{bd}$ for distinct $b,c,d$ other than the root. Connectivity of the line graph of the remaining complete graph forces all its differences to be a single constant. This is the converse ambiguity; total parity of an odd Hamiltonian cycle kills it, but an even one never can. At $n=3$ the single root triangle already proves the assertion. In a fixed path tiling at even order, the ambiguity can change absolute height: the all-forward board at $n=4$ has $H=1$, whereas its converse re-gauged along the same path (reverse chords 02 and 13) has $H=5$. They have the same **entire** unshifted spanning-cycle-packet second-moment deck. One shifted triangle test recovers the missing bit. In language of binary cycle spaces this is the familiar parity boundary for Hamiltonian-cycle generation; see [the Hamilton space paper](https://www.math.tau.ac.il/~krivelev/Hamilton_space-rg2.pdf). The path-moment realization and the prefix-shift test specify the measurement here.

A local single-arc reversal flips precisely the cyclic-order readings containing that undirected edge, a fraction $2/(n-1)$ of all cyclic orders. The adjacent swap of two sites in a cyclic order therefore gives a product reading on the surrounding four-edge difference, with no dependence on the rest of the order. This is the same line-graph propagation mechanism as the entropy note, but on the remaining arrows after quotienting by cuts rather than on all arrows up to converse.

## 3. The ordinary total, Walsh variance, and three-vertex atoms

For a vertex subset $S$ of even cardinality write $\chi_S(g)=\prod_{v\in S}g_v$. The Fourier coefficient of $H_g$ is
$$\widehat H(S)=\frac1M\sum_P\prod_{uv\in E_S(P)}a_{uv},$$
where $E_S(P)$ is the unique subset of edges of the path whose odd-degree vertices are $S$. It is obtained by selecting each gap whose prefix contains an odd number of sites of $S$. This follows by expanding the path indicator as a product of $(1+a_{uv}g_ug_v)/2$. Parseval gives $\operatorname{Var}(H_g)=\sum_{S\ne\varnothing}\widehat H(S)^2$. Thus summing all paths before taking the second moment forgets which seam produced it; the shifted tests keep those cross terms separately.

The selected edges form disjoint runs, whose endpoints are exactly $S$. Reverse the first odd-length run whenever one exists: it preserves the selected positions and changes the monomial sign, so all such terms cancel. The surviving runs have **even edge lengths**, at least two, and consume at least three vertices for each endpoint pair. Hence
$$\widehat H(S)=0\quad \text{if}\quad |S|>2\lfloor n/3\rfloor.$$
More explicitly an unordered system of vertex-disjoint even paths, taken up to reversal, with $e$ selected edges and $b=|S|/2$ paths contributes $2^b(n-e)!$ times its sign to $M\widehat H(S)$: permute the collapsed runs and leftover singleton vertices, and orient the runs. At $n=4$, the quadratic coefficient for $\{u,v\}$ is $(A^2)_{uv}/2$ for the skew sign matrix $A=(a_{uv})$; the scalar variance compresses these labeled coefficients. At $n=6$ the first fourth-order terms use two disjoint three-vertex wedges. This is an exact recursion grammar for intransitivity-sensitive data; it is not metric self-similarity, nor does it prove the Chan–Pak spectrum.

## 4. Bar 12 versus bar 45 is an actual two-route closure

Reread [pp. 12–15, Tables 1–2 and Figure 3](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exotic-four-spheres-detected-by-Khovanov-homology-December-4-2026/paper.pdf#page=13). The bar labels are seam pairs $1|2$ and $4|5$. The slot labels are collars in the boundary $Y$, not names of bars. Polygon 3 has the circuit
$$2{:}4 \xrightarrow{\text{bar 12 self-match}}2{:}5
 \xrightarrow{\text{slot }2|5}5{:}2
 \xrightarrow{\text{bar 45 external match}}4{:}2
 \xrightarrow{\text{slot }2|4}2{:}4.$$
Both twists here are $k=0$, but only the external match reverses the fiber. In the successive bases of the paper the transports are $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$ and $-J$; their composite is the identity, because $J^2=-I$. Forget the relative sign and the lift is wrong even though the two projective classes agree. The framed gluing is not a directed tournament and the integer matrices do not reduce to tournament arrows. The exact transferable rule is a two-route test with reidentified slots and an explicit relative correction: the shifted path-prefix probe applies the corrective switch before comparing the two routes. The older additive tetrahedron seam and this multiplicative return are complementary models, not identical obstructions.

The actionable Chan–Pak test is to tag the protected paths/protected prefix, compare crossed probes before and after a local move, then separate changes of the ordinary count from changes detectable only in these joint seam readings. A next step is finding a small sufficient subfamily on the nonuniform growth pieces; the optimality above is for reconstructing all relative arrows, not for just the two protected heights.
