# Which moment remembers a binary tournament history?

**PROVED.** For every labelled tournament on 23 vertices, adding a vertex whose contacts range over each coset of the punctured binary Golay code gives the same first three moments of its ordinary Hamiltonian path count. The fourth moment has a unique maximizing coset, the code itself. On the Paley tournament the fourth moment recovers the exact Hamming distance of the coset from the code. The full ordinary count there has just twelve possible values, with a large explicit spacing.

The earlier [THM-5272, cut form and bank rigidity](../../../01-canon/theorems/THM-5272-cut-form-and-bank-rigidity-for-one-head-over-a-base-the-commutator-carry-of-the-dyadic-and-triadic-steps-and-27-63-1473-1729-in-the-descent-tree.md) supplies strict pair curvature at one added vertex. The [two-apex chain construction](../chanpak_h23_golay_chains_20261124/APEX-CONTACTS.md) detected octads in the variance for a particular degree-four count. Here one vertex suffices for every base. The sidecar passed down from the [knot rotation and Paley projectors](../frozen_flow_torus_knots_prime_codes_20261130/README.md) is the set of cyclically labelled contact coordinates. A linear space specified by dimension alone loses the octads. The [nine-vertex correction obstruction](../nine_wedge_cube_e61_20261129/CONTRACTION.md) supplies the hostile case for treating contact switches as additive.

## Two histories for each lost check

Let $B$ be any finite labelled tournament and put $H(x)=H(B+x)$, with $x_i=1$ if the new vertex beats $i$. A Hamiltonian path uses at most two incident arcs of the new vertex. Consequently in spins $s_i=(-1)^{x_i}$ its ordinary count has the unique form

$$H(x)=a+\sum_i b_i s_i-\sum_{i<j}q_{ij}s_i s_j,\qquad q_{ij}>0.$$

The second finite difference in bits $i,j$ is $-4q_{ij}$. By THM-5272 it is at most $-2H(B-\{i,j\})$, including the empty complement with count one.

Choose binary linear spaces $C\subset D$ of contact rows on these same labelled vertices, with $[D:C]=2$. Forgetting one parity check merges the two uniform histories $C$ and $D\setminus C$ into $D$. Suppose the minimum weight in $C^\perp\setminus D^\perp$ is $2r$. For every $j<r$ the two child averages of $H^j$ agree. Their first difference is exactly

$$
\mathbb E_C H^r-\mathbb E_{D\setminus C}H^r
=2(-1)^r r!\!\sum_{\substack{S\in C^\perp\setminus D^\perp\\ |S|=2r}}
\ \sum_{M\text{ perfect matching on }S}\prod_{ij\in M}q_{ij}.
$$

In particular the difference has the strict sign $(-1)^r$. The first differing order is always covered by this rule along any nested sequence of codes all containing the all-ones vector, since every dual support then has even size. It holds for the two indicated children of a linear parent. Translating both children can change the signs and cause cancellations.

**Proof.** On a uniform coset $e+C$, the character $s_S$ has average zero off $C^\perp$, and otherwise averages to $(-1)^{|S\cap e|}$. In the difference of children exactly the newly restored checks survive, each with coefficient two. The Fourier degree of $H^j$ is at most $2j$. To produce a support of size $2r$ at order $r$, all factors must be quadratic on disjoint pairs. Ordering the factors gives $r!$ and the pairing sum displayed above. Every pairing has strictly positive absolute weight. This also permits decoding each individual pairing sum by taking the inverse Walsh transform of all labelled coset moments.

The parity check is the binary relation that gives exactly two histories. A tournament with an unmarked last vertex can have many different vertex-deletion histories even up to isomorphism. Neither the index-two recursion nor the coefficients of a single coset moment enumerate all its parents.

## The Golay split

Let $C$ be the punctured binary $[23,12,7]$ Golay code on cyclic coordinates. Its dual is the dimension-eleven shortened code. It has minimum weight eight, and its 506 weight-eight supports are the octads avoiding the deleted coordinate in the extended self-dual code. These octads span the dual. Indeed it is a cyclic subspace in the nonconstant module, whose only irreducible constituents have dimension $\operatorname{ord}_{23}(2)=11$. The cyclic orbit of a single octad therefore spans the dual. The octads of the extended code are a Steiner $S(5,8,24)$. [Golay construction](../frozen_flow_torus_knots_prime_codes_20261130/README.md) · [Curtis, the binary Golay code](https://www.cambridge.org/core/books/art-of-working-with-the-mathieu-group-m24/binary-golay-code/F25287CBCB1DB20040A8CDD993727122)

For every $e$, the first three moments of $H$ on $C+e$ are the full-cube moments. Write $P(O)$ for the positive pairing sum on octad $O$. The first coset-dependent formula is

$$
\mathbb E_C H^4 - \mathbb E_{C+e} H^4
=48\!\sum_{O:\ |O\cap e|\text{ odd}} P(O).
$$

The span shows that equality holds exactly for $e\in C$. The same strict maximum holds for any mixed fourth moment $H_1H_2H_3H_4$ of extensions over four possibly different tournaments on the same 23 labels. In each contributing matching assign its four pairs bijectively to the four factors. All $4!$ assignments again have positive product. This applies in particular to pairs of bases differing in one fixed physical arc, so the comparison can retain both ends of the same flip.

## Exact decoding on the Paley base

For $P_{23}$ translations make all $b_i$ equal, and the all-zero and all-one contact rows both give $H(P_{23})$, forcing $b_i=0$. Square multipliers and translations act transitively on unordered pairs, making all $q_{ij}=d/2$ for one $d>0$. Since $\sum_{i<j}s_is_j=((23-2k)^2-23)/2$ at contact weight $k$, the whole extension polynomial is

$$
H(x)=15\,760\,206\,976\,379\,349
       +1\,260\,053\,371\,878\,063\; k(23-k).
$$

The coefficients are **FINITE-EXACT**. For the coefficient $d$ give the apex just one outneighbor, vertex 0. Paths starting at the apex cancel with the old paths ending at 0 when its contribution as a sink is removed, by vertex transitivity. The remaining gain is $22d$. For each nonempty $S\subseteq V(P_{23})\setminus\{0\}$, put before the apex any path on $S$, then follow the apex by 0 and a path on the remaining vertices. The sum of these products is $27\,721\,174\,181\,317\,386$. This determines the formula for all $2^{23}$ extensions. A single contact flip changes $k$ by one. Its smallest nonzero absolute gain is $2d=2\,520\,106\,743\,756\,126$. Thus both the full polynomial and its failure to supply a unit correction for Chan–Pak have the same explanation in the pair-transitive action.

There is exactly one representative of weight $t\le3$ in every coset, by minimum distance seven and $\sum_{i=0}^3\binom{23}{i}=2^{11}$. The numbers of shortened octads through any 1, 2, or 3 given coordinates are $176,56,16$, respectively, by subtracting from the full design counts those that contain the deleted coordinate. For a coset leader of weight $t$, the number of negatively signed octads is consequently

$$
176t-112\binom{t}{2}+64\binom{t}{3}
\quad=\quad 0,176,240,256\quad(t=0,1,2,3).
$$

Each such octad has $P(O)=105(d/2)^4$. Hence the fourth moment of the actual tournament counts determines $t$. In particular this separation of code distances uses the strictly positive curvature of the physical count.

More explicitly let $u=(H-H(P_{23}))/(2d)=k(23-k)/2$, and let $Z_e(z)=\sum_{x\in e+C}z^{u(x)}$. Complementary contacts give the same exponent. The four polynomials, indexed by $t$, have the following nonzero coefficients. These are distributions of labelled contact rows.

| $t$ | $u$ and coefficient |
|---:|---|
|0| $0:2,\ 56:506,\ 60:1012,\ 66:2576$ |
|1| $11:2,\ 51:154,\ 56:352,\ 60:352,\ 63:660,\ 65:1232,\ 66:1344$ |
|2| $21:2,\ 45:42,\ 51:112,\ 56:224,\ 60:480,\ 63:800,\ 65:1092,\ 66:1344$ |
|3| $30:2,\ 38:10,\ 45:32,\ 51:96,\ 56:240,\ 60:480,\ 63:800,\ 65:1120,\ 66:1316$ |

Every difference between two distinct rows is divisible by $(z-1)^4$ and has multiplicity exactly four there, by equality of the first three moments and the strict separation at order four. The appearance of the fourth power is an integer-polynomial statement about these physical tournament extensions.

## The ternary history at 11 reverses the extremum

For a ternary row $y$ orient the contact at $i$ by $x_i=[y_i\ne0]$. The two nonzero symbols now describe the same physical arc. Let $C_3$ be the punctured ternary Golay $[11,6,5]$ code. Over every labelled eleven-vertex base, the first two moments of $H$ agree on its 243 cosets, and the third moment has a **unique minimum** at the zero coset. For $P_{11}$ the third moment recovers the Hamming distance $0,1,2$ to the code.

Here is the common proof for both characteristics. For a prime $p$, put $s_i=2[y_i=0]-1$. Its one-coordinate Fourier coefficients at each nontrivial character are $2/p$. In the expansion of $H$, the coefficient of any specified two-coordinate character on $i,j$ is $-q_{ij}(2/p)^2$. If the dual code has minimum distance $2r$, then every coset has identical moments below order $r$. For any dual word $w$ of weight $2r$ the coefficient of its character in $H^r$ is

$$
r!(-1)^r(2/p)^{2r}P(\operatorname{supp} w).
$$

Conjugate characters have the same real coefficient. The zero-coset moment minus the moment on $C+e$ is the sum of these coefficients times $1-\cos(2\pi\langle e,w\rangle/p)$. The sign is strict unless $e$ annihilates the span of the minimum-weight dual words. At 11 the shortened dual has dimension five, minimum weight six, and one irreducible cyclic constituent since $\operatorname{ord}_{11}(3)=5$. Its weight-six words span. Thus $r=3$ gives a minimum, whereas the binary code at 23 with $r=4$ gives a maximum. This same proof works on the **extended codes**, with 24 or 12 physical contacts respectively. Each extended code is self-dual. The minimum words supported off the added coordinate span its shortened subspace of codimension one, and a minimum word meeting that coordinate supplies the missing dimension. [Code and coordinate construction](../frozen_flow_torus_knots_prime_codes_20261130/README.md)

For $P_{11}$ the exact polynomial by the same subset recurrence is $H=95\,095+14\,421k(11-k)$, with $k$ the number of nonzero ternary symbols. There are 132 minimum-weight words in the dual. For leaders of weight $0,1,2$ respectively, exactly $0,72,90$ have nonzero inner product with the leader; each such word contributes the same positive cosine defect $3/2$. These finite counts give three distinct third moments. Here are the three normalized polynomials using $u=k(11-k)/2$. The coefficients count ternary rows, including all their sign multiplicities.

| Distance | $u$ and coefficient |
|---:|---|
|0| $0:25,\ 9:110,\ 12:330,\ 15:264$ |
|1| $0:12,\ 5:33,\ 9:135,\ 12:165,\ 14:210,\ 15:174$ |
|2| $0:8,\ 5:48,\ 9:115,\ 12:180,\ 14:195,\ 15:183$ |

Their pairwise differences have a root of multiplicity **exactly three** at $z=1$. Distances 0 through 2 exhaust the cosets by minimum distance five and $1+2\binom{11}{1}+4\binom{11}{2}=3^5$. The contact map forgets the local signs, even though the moments aggregated over a coset still decode its distance.

From this directory, reproduce with

```sh
python3 -B HISTORIES-decode.py
c++ -O3 -std=c++17 HISTORIES-paley.cpp -o /tmp/paley-contact && /tmp/paley-contact
```

The first program covers all 2,048 binary cosets with 4,096 rows each and all 243 ternary cosets with 729 rows each. The second computes the path tables of every subset of the nonroot vertices at both primes. The model retains a designated new vertex and its incident arc labels. Arbitrary relabelling of the enlarged tournament can forget that designation. No assertion about the multiplicity of unmarked isomorphism classes follows from the table.
