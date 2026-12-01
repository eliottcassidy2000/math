# From 21 to 63: six edge bits, a fourth-power lift, and ten reciprocity entries

**PROVED and FINITE-EXACT**, December 1, 2026. Three distinct roles of $21,63$ are kept separate: a cyclotomic factorization, a graph projection, and counts of reversal masks. None implies Chan–Pak or constructs a degree-57 Moore graph.

## 1. Zsigmondy identifies the missing novelty, not the missing height

The arithmetic behind $21\to63$ is
$$
21=\Phi_2(2)\Phi_3(2)=3\cdot7,\qquad
63=\Phi_2(2)\Phi_3(2)\Phi_6(2)=3^2\cdot7 .
$$
The sixth cyclotomic layer is $3$ again. Neither $3$ nor $7$ has order 6 for the base 2 (their orders are 2 and 3). This is exactly the nontrivial Bang–Zsigmondy exception for $2^n-1$. [Zsigmondy's original paper](https://zenodo.org/records/2131326) · [Earlier repo exception and dynamical comparison](../collatz_mod6_20260917_zsigmondy_triad.md).

There is an elementary target-first version across all integral bases $a\ge2$. The quotient from $(a^3-1)(a+1)$ to $a^6-1$ is $a^2-a+1$. Any prime $q\ne3$ dividing it has $\operatorname{ord}_q(a)=6$: it divides $a^3+1$, cannot divide $a+1$ (their gcd divides 3), and $a^2-a+1$ is odd. When 3 divides the quotient, $a\equiv-1\bmod3$, and substitution gives 3-adic valuation exactly one. Thus the only base with **no new primitive prime** in this last factor is $a=2$. The separate tournament result is that 21 is forbidden and 63 has a witness; multiplying the latter by three via ordered joins gives the whole later $7\cdot3^k$ ray. This depends on an actual tournament, not on the prime-support argument. [The three inherited thresholds on this ray](../chanpak_63_group_actions_20261129/README.md).

## 2. The exact quotient of the fourth-power contact graph

For $k\ge1$ put $n_k=7\cdot3^k$. On residues modulo $n_k$, retain the arc $x\to y$ when $y-x$ is a **fourth power of a unit**. This is a partial orientation, not a complete tournament. Modulo 7 fourth powers are exactly $\{1,2,4\}$; modulo $3^k$ they are exactly the units congruent to 1 modulo 3. Indeed the cyclic unit group has order $2\cdot3^{k-1}$, so the fourth-power image has size $3^{k-1}$ and is contained in that class. Hence every retained arc at 21 lifts to all possible arcs between its two fibres at 63, and in general the digraph is the independent $3^{k-1}$-fold blowup of the one at 21. The prime support is unchanged but the phase addresses are real.

The Jacobi probe instead **changes its symmetry type**: for units,
$$
\left(\frac{d}{n_k}\right)=\left(\frac d7\right)\left(\frac d3\right)^k .
$$
At $k$ odd its sign relation is symmetric under negation, at $k$ even antisymmetric. At 63 this probe ignores the mod-3 sign, while the fourth-power contact still requires it to be $+1$. Nonunits remain excluded throughout.

There is a direct obstruction to treating this as a graph realization of the counts 21 or 63. On CRT addresses $(a,b)\in\mathbb Z/7\times\mathbb Z/3^k$, for every $a$ and every $t\in[0,3^{k-1}-1]$ there is a directed triangle
$$
(a,3t)\to(a+1,3t+1)\to(a+3,3t+2)\to(a,3t).
$$
Its differences modulo 7 are $1,2,4$ and each difference is 1 mod 3. These triangles partition all sites. In **any tournament completion** the [ordinary cycle-packing formula](https://arxiv.org/abs/2307.05569) counts their subpacks, giving at least $3^{7\cdot3^{k-1}}$ Hamiltonian paths. In particular the natural residue digraph on 63 vertices cannot be completed to a tournament of height 63.

The two inherited pairs have an exact small reading here. Under the [gap coordinate and inverse Collatz dictionary](../session297_parity_cutoff_20261113/BRIDGES.md), $\{3,10\}$ is the gap pair in $(H-1)/2$, and $\{4,11\}$ an independently defined inverse $3x-1$ pair. Each has width 7. Modulo 7 the first pair collapses to 3, a nonsquare, and the second to $4=-3$, a square and a fourth power. Thus the $+1$ translation toggles the Legendre sign **on these two residues**, and $x\mapsto14-x$ exchanges the two pairs. But the full fourth-power contact does not collapse $4$ and $11$: the two have opposite unit signs modulo 3. The integer pair comparison does not transport either dynamical orbit or a forbidden tournament count.

## 3. The six arcs yield exactly 21 triples and, without a marked vertex, 57

On a fixed four-site board, a **difference mask** is one subset of the six arcs to reverse. This is a binary vector space of dimension six. Group the six arcs into their three opposite-edge pairs. Mark a vertex $v$ and order each opposite pair by putting its edge through $v$ first. Read the two bits in the normal basis $(\omega,\omega^2)$ of $\mathbb F_4/\mathbb F_2$. The mask space is then $\mathbb F_4^3$ with its labelling determined by $v$ (the order of the three coordinates does not matter).

The 63 nonzero masks partition into **21 triples**
$$
\{x,\omega x,\omega^2x\}.
$$
This is a literal meaning of $21\cdot3=63$ on the four-site tournament: projective direction times nonzero phase. Each two-bit coordinate has fourth-power map equal to the identity, while swapping its two edge positions is the square/Frobenius map. These groups act on reversal masks, not on the Hamiltonian path counts; no path-count multiplication follows.

The partition depends on the marked vertex, in an exact way. When the mark moves from $v$ to $w$, the matching containing edge $vw$ is unchanged, and the other two coordinate bits are exchanged. In field coordinates this is identity in one coordinate and conjugation in two. A line is common to the two spreads **iff** its support lies entirely in the fixed coordinate or entirely in the two conjugated coordinates. Otherwise the two occupied changes prescribe different scalars when comparing the image of $\omega x$ with the image of $x$. Thus exactly six lines are shared by each pair of spreads. Keeping **all four** marked versions gives the following unmarked, $S_4$-invariant family:

| Nonzero coordinate support of a line | Distinct triples across all four spreads | Number of spreads containing each triple |
|---|---:|---:|
| 1 | 3 | 4 |
| 2 | 18 | 2 |
| 3 | 36 | 1 |
| Total | **57** | |

For example, for a support of size two one gets three lines from each mark; each of these is identified with its counterpart for one other mark (conjugate both occupied coordinates or neither). On full support none are identified. Each of the 9 single-coordinate masks is on one line, the 27 masks of support two are on two lines each, and the 27 full-support masks are on four lines each. On full support, write the three $\mathbb F_4^\times$ phases as exponents in $\mathbb F_3^3$: the 36 triples are the affine lines in the four body-diagonal directions $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$. This is a concrete **57-object alphabet** obtained by forgetting the mark, not a degree-57 Moore adjacency. For instance the graph joining these triples by nonempty intersection has three isolated coordinate-axis triples. Compare the earlier [15 binary labels and fivefold spread](../moore_nested_torsion_list_codec_20261201/README.md): both record a phase inside a line, but their spread dimensions are different.

### The subfield explanation inside the same 63 masks

For a chosen mark, identify the three field coordinates with $\mathbb F_{64}$ by choosing an $\mathbb F_2$-basis of its $\mathbb F_8$ subfield. It is an $\mathbb F_4$-basis too: if a dependence has coefficients $a_i+\omega b_i$ with $a_i,b_i\in\mathbb F_2$, a nonzero $b$ part would put $\omega$ in $\mathbb F_8$, impossible. Then
$
\mathbb F_8^\times\mathbb F_4^\times
\subseteq\mathbb F_{64}^\times
$
has size $7\cdot3=21$, since the subfields intersect in $\mathbb F_2$. Its three cosets partition all 63 nonzero masks. Projectively each coset consists of seven points of a copy of the Fano plane, obtained from $\mathbb F_8$ as a three-dimensional binary subspace. This is the [Baer-plane pattern in the archive](../../../05-knowledge/results/baer_partitions_deep_88.out), now synchronized with the six edge bits.

Zsigmondy's exception does **not** mean that no element has exact field degree six. The union of proper subfields is $\mathbb F_4\cup\mathbb F_8$ with ten elements including zero, leaving 54 exact-degree-six elements and nine Frobenius orbits of size six. Their possible orders are $9,21,63$, with counts $6,12,36$. In particular the missing primitive *prime* is not a missing degree or a missing phase. In the underlying binary mask space, the seven nonzero masks which toggle both edges or neither in each opposite pair do not depend on the mark. The four spreads give four versions of their seven-line Fano packet; across them these account for exactly **13** distinct lines (three axes, two per two-coordinate support, and four on full support).

## 4. Four vertex bits plus six arc bits: an arithmetic quartic array

The [earlier Legendre tournament](../analogy_reduction_atlas_20261025/QR_TOURNAMENT.md) orients distinct primes $p_i,p_j\equiv3\bmod4$ by the sign $S_{ij}=(p_i/p_j)$. Quadratic reciprocity makes $S$ skew off-diagonal. In each such residue field the fourth-power test gives exactly the same bit (squaring is a permutation of its odd-order square subgroup). There is one natural supplementary bit at each vertex, $d_i=(2/p_i)$, distinguishing $3$ from $7\bmod8$. Thus
$$
\underbrace{4}_{\text{vertex signs}}+\underbrace{\binom42=6}_{\text{edge signs}}=10
$$
is an actual ten-bit arithmetic carrier. These signs are **independently prescribable** on labelled sites. At the next prime specify its residue mod 8 for its mark and one square or nonsquare residue modulo each previous prime for the desired arrow (reverse signs by reciprocity if needed). CRT gives a reduced residue class and Dirichlet supplies primes in it. No quartic reciprocity law is asserted; the fourth-power test collapses to the quadratic one precisely in this sector. [Reciprocity law](https://wstein.org/edu/Fall2002/124/stein/main.pdf#page=61).

There are **48** unlabelled four-site types with the vertex signs kept, not four or ten. In Burnside's count the identity fixes $2^{10}$ labelled arrays, each of the eight three-cycles fixes 16 (two vertex orbits and two arrow choices on two edge orbits), and every even-order permutation would give a forbidden involution of a tournament. More generally with $c$ vertex colors the formula is $(64c^4+32c^2)/24$. The exact prime-prefix census finds 45 types through 71, all 48 through **79**, the **12th prime congruent to 3 mod 4**. The final three types have witnesses $(7,23,71,79)$, $(7,31,67,79)$, and $(11,19,67,79)$. They all have three Hamiltonian paths, and this finite coincidence with the [sharp Waring witness 79 and the previous dozen atlas](../hexagon_twelve_nineteen_20261201/README.md) is not a general relation between additive representability and prime prefixes.

The ten entries admit a genuinely quartic observer. Put $D=\operatorname{diag}(d_i)$ and $F=\operatorname{Pf}(S)$, with $S_{ii}=0$. Direct expansion gives
$$
\det(D+S)=\prod_i d_i+\sum_{i<j}d_i d_j+
(s_{12}s_{34}-s_{13}s_{24}+s_{14}s_{23})^2 .
$$
The last square is $F^2=9$ exactly for the triangle with a common source or with a common sink; otherwise it is $1$. This follows by evaluating the four four-site tournament classes (transitive, two cones, and strong), or by the 64-case replay. Thus $\det(D+S)$ is 16 for a cone and a uniform mark, 8 for a cone with mixed marks or a noncone with uniform marks, and zero exactly for a noncone with mixed marks. The observer loses which sort of cone it is, and conflates the transitive and strong boards. If the squared Pfaffian is retained, the **one extra derived bit** “has a vertex dominating all others” exactly splits both ambiguities. This is a concrete sidecar, not an eleventh free arrow sign and not a proof equating the two integer pairs.

Run **node replay.js** for the cyclotomic control, actual residue triangle partitions, all labelled four-site sign arrays and the shortest prime prefix, and the four opposite-edge mask spreads.
