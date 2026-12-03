# The pentagon ambiguity, prime circulants and Pythagorean quarter-turns

**PROVED** below are the single-defect multiplier classification, the number of resulting prime-order tournament classes, the exceptional loss of a module at five, and the Gaussian quarter-turn theorem. Finite claims about specific Hamiltonian counts and optimal degree probes are marked **FINITE-EXACT**. The prime in the multiplier theorem is the **number of sites**. A prime prescribed as the **number of paths** in a much smaller tournament is a different parameter.

## Why the first hidden score bit is a pentagon

Fix the labelled Hamiltonian spine $0\to1\to\cdots\to n-1$ and fix the direction of the closing chord. The undetermined edge graph is $K_n-C_n$. Given outdegrees at the ordered sites, subtract the fixed boundary wins. Two orientations with that residual score differ by reversing an Eulerian arc set: on the changed arcs, every vertex has equally many old wins and old losses. Such a set is a union of directed cycles. Conversely reversing any such union preserves the score. This is the ordinary vertex-edge incidence map on the residual graph.

For $n=3,4$ the residual graph is empty or a matching. For $n=5$ it is exactly the pentagram $0,2,4,1,3,0$. Its only nonempty Eulerian arc set uses the entire pentagram with a cyclic orientation. Thus for each fixed boundary direction exactly one ordered score has two different labelled frames; all other score fibres are singletons. In the repository's lexicographic free-edge masks the cases are as follows.

| Boundary | Masks | Ordered outdegrees | Merged classes | Ordinary path counts |
|---|---|---|---|---|
| Closed | 22 and 45 | $(2,2,2,2,2)$ | 22 and 22 | 15 and 15 |
| Open | 18 and 41 | $(3,2,2,2,1)$ | 13 and 6 | 13 and 11 |

Every listed mask is fixed by path reflection, so its line is blue. The complement pairs are $45\leftrightarrow18$ and $22\leftrightarrow41$. The two closed frames are isomorphic by the permutation $x\mapsto3x$ modulo 5. This permutation exchanges the two possible step sizes on the five-point circle. Its consequence changes when the closing arc is distinguished: the two open frames have different Hamiltonian counts. Mask 41 even has two proper nontrivial modules $\{0,3\}$ and $\{1,4\}$, whereas mask 18 has none. Here a module means a set seen uniformly by each vertex outside it. The complete five-site enumeration gives exactly three indecomposable classes, masks 5, 13 and 22, of heights 9, 13 and 15. These are the classical three prime five-vertex tournaments. [Liu, definitions and Figure 1](https://arxiv.org/abs/1208.0398) · [Exact frame checker](five_check.py)

**The counterfeit.** Crossing the open ends of the blue arrows $4\to6$ and $22\to13$ gives $4\to13$ and $22\to6$, in closed-to-open order. The second arrow genuinely exists, as the table shows. The first is impossible. The only closed blue flag of class 4 has free signed degree vector $(1,2,0,-2,-1)$; the only open blue flag of class 13 has $(1,0,0,0,-1)$. Complement negates each coordinate. The endpoint quotas ignore that coordinate matching. The four-choice visualization concerns the separate residual ambiguity of the **black** incidence matrix after reporting sorted score profiles; its first choice of switched block changes the $6,13$ block. [Original blue example](../metagraph_colored_flow_cycle_packets_20261203/README.md) · [Both black blocks and all four tables](../metagraph_parity_views_20261203/COLOR.md)

**FINITE-EXACT, sharp probe budget.** The entire five-site colored directed class matrix is forced by supplementing separate open and closed margins with only two shared local observations. At position $i$, tag the line by the unordered pair $\{d_i,4-d_{4-i}\}$ of open-frame outdegrees as read in the two reflections. A closed frame computes the open degrees by complementing its nonspine arcs. One may choose any one position in $\{0,4\}$ and any one in $\{1,3\}$. These are exactly the four successful two-position sets, even when each probe loses its own reflection order separately. No single position suffices. The criterion is that within each color and each tag, all occupied class pairs have the same open label or all have the same closed label. Such a star is forced by its margins. Otherwise two nonincident cells have a legal crossed pairing changing the matrix. The checker applies this test to all 32 normalized open frames, grouping the black reflection partners, and to every singleton or pair of positions. Keeping *all* ordered degrees also explains the sufficiency directly by the unique-fibre theorem and the common closed label 22 in the exceptional fibre. [Star criterion and earlier arbitrary-tag optimum](../metagraph_parity_views_20261203/COLOR.md) · [Two-probe checker](five_check.py)

## The switch graphs are an icosahedral double and a Fano graph

**FINITE-EXACT isomorphisms with a direct certificate.** Allow all labelled tournaments of a given score vector, and join two when they differ by reversing a directed **triangle**. Within a fixed vector this is equivalent to Hamming distance three in the full ten-arc word: the three changed arcs must balance, so they form a directed triangle. This operation is distinct from the four-arc moves on regular tournaments. [Four-arc icosahedra and six-arc distances](GEOMETRY.md)

For score $(2,2,2,2,2)$ the triangle-switch graph has 24 vertices and is the **bipartite double cover of the icosahedral graph**. A switch joins opposite sheets and projects to an icosahedron edge. For score $(3,2,2,2,1)$ the switch graph has 14 vertices and is the **point–line nonincidence graph of the Fano plane**. Write its points as the seven nonzero vectors in $\mathbb F_2^3$ and its lines as nonzero linear forms. A switch means $x\cdot y=1$. In particular each vertex has four neighbors and two same-side vertices have exactly two common neighbors. The three nonneighbors on the opposite side are the incident Fano line or the three incident lines at a point.

These isomorphisms can be checked without a graph-isomorphism library. Encode all ten pairs $i<j$ in lexicographic order, least bit first, with 1 meaning $j\to i$. For the icosahedron use the vertex order $N,U_0,\ldots,U_4,L_0,\ldots,L_4,S$, with $N$ adjacent to each $U_i$, $S$ to each $L_i$, each pentagon cyclically connected, and $U_i$ joined to $L_i,L_{i-1}$. The rows give the respective full tournament words on the two sheets. For the Fano rows order binary vectors or forms by their integer codes 1 through 7.

| Geometry | Word lists in coordinate order |
|---|---|
| Icosahedron, first sheet | 76, 613, 341, 217, 668, 710, 355, 313, 410, 682, 806, 947 |
| Icosahedron, second sheet | 725, 326, 105, 284, 202, 556, 821, 467, 697, 918, 739, 298 |
| Fano points | 40, 68, 402, 674, 209, 305, 660 |
| Fano lines | 152, 276, 97, 689, 290, 194, 548 |

Exhausting the 1,024 binary words verifies that the lists cover the score fibres. Comparing every pair of listed words gives the stated edge rule in both directions. In these coordinates, **opening the labelled chord** gives another isomorphism: the induced graph on the 12 regular states with $4\to0$ maps onto the Fano graph with words 40 and 152 removed. These are an adjacent point and line, namely a nonincident point–line pair. Indeed toggling the one shared coordinate preserves every Hamming distance, and the other 12 open words all have $0\to4$. The common induced graph has 21 edges. The closed pentagram words 22 and 45 of the six-bit frame become 76 and 298 in the full code: opposite icosahedral poles on opposite sheets. Opening their chord gives full codes 68 and 290, the incident Fano point 2 and line 5. Both of these pairs lie at triangle-switch distance three.

**Hamiltonian counts from Fano distance.** Let $e$ denote the distinguished edge $\{40,152\}$. The entire open fibre has path count 15 on the two endpoints, 11 on the six states at distance one from $e$, and 13 on the six states at distance two. Equivalently, off $e$, a point nonincident to the distinguished line (or a line nonincident to the distinguished point) has 11 paths; incidence gives 13. The checker counts all 120 possible traversals at each board. This supplies an actual finite-geometric selector for the 11 versus 13 alternatives in the counterfeit. [Explicit isomorphism and path checks](five_check.py)

**PROVED. The Hamiltonian counts select a subgroup of order 12.** The side-preserving automorphisms of the full point–line nonincidence graph form $\mathrm{GL}(3,2)$ of order $7\cdot6\cdot4=168$. Indeed an incidence automorphism on points preserves the third point $x+y$ on every line through $x,y$, hence extends by zero to a linear map. The Hamiltonian count coloring specifies the distinguished edge $e=\{p,\ell\}$ exactly. Here $p$ is a nonzero vector, $\ell$ a nonzero form and $\ell(p)=1$. The color-preserving group that fixes the two sides is therefore $\mathrm{GL}(\ker\ell)=\mathrm{GL}(2,2)\cong S_3$, acting via the direct sum $\langle p\rangle\oplus\ker\ell$. There is also a commuting polarity swapping the two sides and the endpoints of $e$. In coordinates $\alpha p+x$ the form
\[
 B(\alpha p+x,\beta p+y)=\alpha\beta+\det(x,y)
\]
is symmetric and nonsingular, and every invertible binary two-by-two matrix preserves it. Thus the **full** group of graph automorphisms preserving the ordinary Hamiltonian count is $S_3\times C_2$. Conversely every member preserves the distance shells around $e$, and the connected bipartite graph admits no third possibility for its two sides. The counts reduce 168 incidence symmetries on each fixed choice of sides to six.

## When can multiplication exchange all the remaining chord directions?

For an odd modulus $n\ge3$, choose a set $D$ with $1\in D$ that contains one representative of each pair $\{d,-d\}$ of nonzero residues. The closed circulant $C_D$ directs $x\to x+d$ for each $d\in D$. Its spine and closing arc of step 1 give the directed boundary cycle. Put $D^*=\{1\}\cup-(D\setminus\{1\})$. Replacing $D$ with $D^*$ reverses every remaining chord. The actual open mate of $C_D$ is obtained by opening the boundary of $C_{D^*}$. Reflection of the spine followed by converse fixes every circulant frame, including its open mate. All their metagraph lines are blue.

**PROVED.** A solution $D$ and a unit $\lambda$ with $\lambda D=D^*$ exist exactly for prime $n$. For a prime $p$, every solution is given by
\[
       h=(p-1)/2,\quad g\text{ a primitive root},\quad
       D(g)=\{1,g,\ldots,g^{h-1}\},\quad \lambda=-g .
\]

Here is a general parity test that gives the classification. A unit $g$ permutes the unordered sign pairs. On a pair orbit of length $\ell$, count the positions where $g$ sends the chosen representative to the opposite of the next chosen representative. The parity is odd if $g^\ell x=-x$ and even if $g^\ell x=x$. This follows by multiplying the transition signs. Conversely *any* mismatches satisfying these orbit parities can be realized: choose the sign at one representative per orbit and transport it around. There are exactly $2^b$ unnormalized choices for each allowed pattern if there are $b$ orbits.

For the proposed exchange take $g=-\lambda$. The condition becomes $gD=(D\setminus\{1\})\cup\{-1\}$, with the only mismatch on entering the pair of 1. On the sign pairs represented by **units**, every orbit has the same length, the order of $g$ in the unit group modulo $\{\pm1\}$. The return sign $g^\ell$ is common to them all. Since exactly one unit orbit has odd parity, it must be the only unit orbit, with $g^\ell=-1$. Hence $g$ generates the entire unit group. If $n$ is composite, take any prime divisor $q<n$. Reduction of the unit group surjects onto $\mathbb F_q^\times$ (by CRT, or by lifting to the prime powers dividing $n$), so $g\bmod q$ generates that group. On the nonzero residues $(n/q)\mathbb F_q^\times$, some power of $g$ acts as negation. All these are nonunits, forbidden any mismatch. This contradiction proves necessity. For a prime the displayed half-interval works. The single mismatch and the initial choice $1\in D$ uniquely determine every sign. No composite nonmultiplicative isomorphism is ruled out by this test.

**Exact class count.** For $p\ge5$ the number of distinct ordinary closed tournament classes in this construction is $\varphi(p-1)/2$. First $D(g^{-1})=D(g)^*=-gD(g)$, so inverse primitive roots give the same class. Any isomorphism between two prime-order circulants can be replaced by an affine permutation. Indeed the translation subgroup of order $p$ and its isomorphic image are Sylow $p$-subgroups of the target automorphism group, since $p!$ has just one factor $p$. Conjugate the image onto the translation subgroup with a target automorphism. The adjusted isomorphism normalizes translations, hence is affine. Its translation part does not affect the difference set.

Suppose, therefore, that $uD(g)=D(g^k)$. In exponents to base $g$, the left side is a translate of the half-interval $[0,h-1]$ in $\mathbb Z/(2h)$. The right side loses exactly one element under translation by $k$. A half-interval loses exactly $\min(k,2h-k)$ elements for $0\le k<2h$, forcing $k=\pm1$. This proves the class count. At $p=3$ the only primitive root is its own inverse; the single directed triangle gives one class.

## When does opening create a module?

**PROVED.** For the above family both open mates are indecomposable at every prime $p\ge7$. At $p=5$ the opposite outcomes are recorded in the five-site table.

1. A module in a regular tournament induces a regular tournament, because each of its vertices has the same external wins. A regular tournament is strongly connected: a nontrivial one-way cut would make the mean outdegree on its winning side strictly larger than the mean on the losing side. Two modules neither disjoint nor nested cannot both induce strongly connected tournaments. An element in the second outside the first sees the first uniformly, and each element in the first outside the second sees that element and the intersection uniformly. Hence the first module has a nontrivial one-way cut. In a prime-order regular circulant, the translates of any proper module of size at least two would therefore partition the prime number of vertices into equal blocks. Thus $C_D$ has no such module.
2. A module of size $k\ge2$ created by reversing one arc in $C_D$ must contain exactly one of its endpoints. All the vertices of the module have equal external wins after the change. Their internal degrees consequently agree except for one deviation by $+1$ or $-1$. The internal degree sum is $\binom{k}{2}$. Modulo $k$, this sum is zero for odd $k$ and $k/2$ for even $k$. This forces $k=2$.
3. Put $Q(t)=|D\cap(D+t)|$. If two vertices differing by $t$ become a module, their original out-neighborhoods differed at exactly one outside vertex, repaired by the arc reversal. Inside the pair their two rows differ at exactly one more coordinate. Therefore $|D\triangle(D+t)|=2$. Since $p$ is prime, the shift by $t$ is a single cycle, so $D$ is a single additive interval of length $h$ along that cycle.
4. Scale the additive coordinate to interval step 1. Then $Q(s)=h-\|s\|_p$ for least absolute residue $\|s\|_p$. The sets $D$ and $gD$ differ by replacing one element. At a fixed nonzero displacement, such a replacement can raise or lower the intersection count by at most two, since an element participates in at most two pairs. Using $Q_{gD}(g)=Q_D(1)=h-1$ gives $\|g\|_p\le3$, and using $Q_D(1)$ versus $Q_{gD}(1)$ gives $\|g^{-1}\|_p\le3$. The rescaling does not change $g$ or the one-element replacement. For $p\ge11$, the signed representatives of $g,g^{-1}$ then have product of magnitude at most nine congruent to 1, forcing product 1 and $g=\pm1$, impossible. For $p=7$ the inverse primitive pair is $3,5$. Checking the two open frames finds no pair module by the preceding reduction. [Small-prime checker](five_check.py)

## A quarter-turn with an exact Pythagorean count

For coprime positive $a>b$ of opposite parity put $c=a^2+b^2$. The primitive triple is $(a^2-b^2,2ab,c)$. Set $r=ab^{-1}\bmod c$. The map $\mathbb Z[i]\to\mathbb Z/c$ sending $i$ to $r$ is onto. Its kernel contains the ideal generated by $a-bi$, of index $c$ by the determinant of multiplication. Hence that ideal is the whole kernel. A Euclidean quarter-turn of the square lattice descends to multiplication by $r$ on this $c$-point quotient. It satisfies $r^2=-1$. This provides the geometry without identifying a star polygon with a rigid motion of an ordinary plane pentagon.

**PROVED.** For every choice of a sign representative of each nonzero pair modulo $c$, quarter-turn transport disagrees with exactly $(c-1)/4$ of those choices. In fact $\gcd(r\pm1,c)=1$, since any common odd divisor divides $r^2+1$ and $r^2-1$. Every projective orbit therefore has length two and return sign negative. The orbit-parity lemma forces exactly one mismatch on each orbit of length two.

| Primitive legs | $c$ | Quarter-turn mismatches | Closed multiplier-exchange classes |
|---|---:|---:|---:|
| 3, 4 | 5 | 1 | 1 |
| 8, 15 | 17 | 4 | 4 |
| 32, 255 | 257 | 64 | 64 |
| 512, 65,535 | 65,537 | 16,384 | 16,384 |
| 5, 12 | 13 | 3 | 2 |
| 7, 24 | 25 | 6 | 0 |

Among prime hypotenuses $p\equiv1\bmod4$ this equality **characterizes the Fermat primes**. Indeed $\varphi(p-1)/(p-1)=1/2$ exactly when the even number $p-1$ has no odd prime factor. If $2^d+1$ is prime, $d$ has no odd factor greater than 1. The two counting problems even admit an explicit bijection once a primitive root $t$ is chosen. For $p-1=2^d$ the quarter-turn orbit of $t^j$ is its coset modulo the four fourth roots of unity. Send it to the exchange class indexed by the inverse-pair of primitive roots $\{t^{5^j},t^{-5^j}\}$. The units modulo $2^d$ up to sign are generated by 5: for $d\ge3$ the successive squarings give $v_2(5^{2^k}-1)=k+2$, and no power of 5 is $-1\bmod4$. At $d=2$ the quotient is trivial. Thus the map is well-defined and bijective. This identification depends on $t$, and the single-step quarter-turn exchange occurs only at $c=5$.

## What happens to the two Hamiltonian counts?

The two open mates of one closed prime class can be computed by working in one $C_{D(g)}$. Reverse either the boundary arc of difference 1, or the arc of difference $(-g)^{-1}=g^{h-1}$ ending at the same site. Multiplication by $-g$ identifies the latter change with opening the other closed frame. All closed degrees are $h$ and all open ordered degree vectors in their boundary frames are $(h+1,h,\dots,h,h-1)$.

**FINITE-EXACT.** The following are ordinary directed Hamiltonian path counts. The $p=17$ rows exhaust its four classes.

| $p$ | $g$ | Closed | Open at step 1 | Open at last step |
|---:|---:|---:|---:|---:|
| 5 | 2 | 15 | 13 | 11 |
| 7 | 3 | 175 | 157 | 151 |
| 11 | 2 | 93,467 | 88,165 | 88,125 |
| 11 | 7 | 92,411 | 87,327 | 87,383 |
| 17 | 3 | 13,506,158,929 | 13,167,144,257 | 13,173,268,677 |
| 17 | 5 | 13,486,964,977 | 13,154,348,199 | 13,152,083,603 |
| 17 | 10 | 13,507,244,311 | 13,174,364,549 | 13,179,402,655 |
| 17 | 11 | 13,540,194,969 | 13,214,247,713 | 13,209,106,649 |

The difference of two at five already becomes six at seven. The prime multiplier theorem prescribes genuine blue incidences and the number of their closed classes; it does not prescribe an arbitrary ordinary Hamiltonian count.

## Other sharp five-site boundaries from the repository

| Source data retained | First loss at five | What distinguishes the outcomes |
|---|---|---|
| $H=15$ in a five-site source | The two-point-cover polynomials can be $t^5+8t^3+6t$ or $t^5+10t^3+4t$. Through four there is only one undetermined nonleading coefficient. | The count after a common two-terminal extension reads the two different coefficients. [Path-cover proof](../chanpak_pair_cover_readout_20261114/PROOF.md) |
| All ordered path-cover counts, as well as $H=3$ and automorphism order 3 | In the ordinal words $I I C$ and $I C I$ ($C$ a triangle), the 32 one-vertex attachments yield the same mean and different variances $279/4$ and $351/4$. Through four, equal-$H$ classes are equal or converse. | Keep which vertices own the incoming and outgoing attachment arcs. [Exact minimal example](../tournament_joint_parity_20261102/audit_growth.md) |
| A strong tournament and a specific arc | A strong arc first has zero Hamiltonian-path usage at five. | Whole-graph strong connectivity does not guarantee a path using a prescribed arc. [Small census and extension](../session319_arc_usage_and_signed_cycles_20261113/ARC_USAGE_SHADOW.md) |
| All folded one-wedge marginals and the supplied score-port inventory | At five there is one ambiguous pair, with the two views $\{00,11\}$ or $\{01,10\}$. | One covariance is $+1/4$ or $-1/4$. This failure disappears at six and returns at seven. [Exact covariance analysis](../metagraph_covariance_fold_and_reciprocity_20261203/README.md) |
| A reflection-invariant linear tag of the blue address | At orders three and four, rank zero suffices. Starting at five the full affine-linear address rank is necessary. | Two site-score queries above are nonlinear shared tags and the cost models differ. [Blue tag theorem](../metagraph_parity_views_20261203/COLOR.md) |

A common question in these examples is whether a proposed next operation is constant on every fibre of the observed data. For instance closed class 22 and its degree vector have one value, while the two ways to distinguish its closing arc lead to open path counts 11 and 13. On the Gaussian quotient the relevant fibre is a sign orbit and its missing datum is a parity. No equality of Hamiltonian readouts for arbitrary tournaments follows from equality of these marginal observables.

**Reproduction.** Run the [frame, clock and lattice checker](five_check.py) with Python 3. It exhausts all five-site frames, all units and all normalized signs through odd order 21, and the listed finite geometric checks. Compile [five_check_counts.cpp](five_check_counts.cpp) with a C++17 compiler and run it for all inverse primitive-root pairs at the primes through 19, using subset path counts. The algebraic existence, prime classification, and quarter-turn results above hold at all stated orders.
