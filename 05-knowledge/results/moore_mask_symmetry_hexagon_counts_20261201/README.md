# The rooted mask symmetry test and the two geometric hexagon tournaments

**PROVED and FINITE-EXACT**, December 1, 2026. These sharpen the [57 reversal-mask labels](../zsigmondy_quartic_tetrahedral_63_20261201/README.md) and the [eight 19-cell arrow rules](../hexagon_twelve_nineteen_20261201/README.md).

## 1. Only one nontrivial linear branch symmetry could lift

Use the 57 reversal-mask triples as addresses for the 57 heads at a root of a hypothetical degree-57 Moore graph. Require the automorphisms under consideration to fix the root and act on those branch labels by binary-linear transformations of the six-bit mask space. This is an additional chart requirement, not a hypothesized symmetry of every graph.

The full linear group preserving the label triples is $\mathrm{GL}(2,2)^3\rtimes S_3$. A nonzero mask of support size one, two, or three in the opposite-edge coordinates belongs to respectively one, two, or four of the 57 triples. The three triples on incidence-degree-one masks therefore recover the three binary planes, which a linear symmetry must permute. Conversely, in each occupied coordinate the three nonzero values may be written as phase exponents in $\mathbb F_3$. Every element of $\mathrm{GL}(2,2)$ acts there as $t\mapsto\pm t+c$. For each fixed support the family contains all affine lines of directions with entries $\pm1$, up to simultaneous sign; hence all these operations and permutations of coordinates preserve it.

An order-three coordinatewise transformation is a phase translation. For its shift vectors of support one, two and three its fixed-label counts by label support are respectively $(3,6,0),(3,3,0),(3,9,9)$. To see this, on a two-coordinate support the allowed lines have directions $(1,\pm1)$. A restricted translation with zero, one or two nonzero coordinates fixes respectively six, zero or three of those lines. On full support a nonzero translation fixes nine lines if and only if all three shifts are nonzero. Thus the totals for nonidentity translations are 9, 6 and 21.

An order-three Moore automorphism fixing the root fixes either one vertex or a Petersen graph, hence zero or three heads. The action of the root stabilizer on heads is faithful: any nontrivial kernel would contain a prime-order element fixing at least 58 vertices, excluded by the known fixed-subgraph alternatives, the 37-vertex bound at order seven, and the absence of involutions. These inputs are [Ishida, Lemma 2.2, Theorem 1.1 and §7.1](https://arxiv.org/html/2606.29183v2). Hence a compatible group has odd order and meets the coordinatewise group trivially (its odd-order part there is contained in the translations). It injects into $S_3$, leaving only the trivial group or $C_3$.

If present, the nontrivial group is conjugate in the linear label group to the pure cycle of the three coordinates. For an order-three lift through the affine coordinate maps, the product of the three signs is $+1$ by cubing, so change individual coordinate signs to remove them. The remaining three translation constants sum to zero, so changing coordinate origins removes them. The pure cycle fixes exactly the three labels
~~~
{000,111,222}   {012,120,201}   {021,102,210}
~~~
where the digits are full-support phase exponents (digit 0 means exponent 0, not an absent coordinate). Indeed invariant support must be full, the only invariant direction is $(1,1,1)$, and its invariant cosets are the phase-sum-zero ones. The actual fixed subgraph is therefore Petersen. In the root chart its six distance-two sites occupy two positions on each of the three fixed branches; the three pairwise degree-one matchings on those positions form a single six-cycle by triangle-freeness. No claim is made for arbitrary, nonlinear label actions.

## 2. What the surviving case forces outside that Petersen

**New completion constraint.** Suppose an order-three automorphism fixes a Petersen graph in a hypothetical degree-57 Moore graph, as the compatible nontrivial case above must. The other 3,240 vertices form 1,080 three-orbits. No orbit contains an edge, since an edge from a vertex to one of its translates would give a triangle. A moved vertex has at most one fixed neighbor by the unique radius-two route inside Petersen. The ten fixed vertices have 54 moved neighbors each, so 180 three-orbits have one fixed neighbor and 900 have none.

Between distinct moved orbits use an offset set in $\mathbb Z/3$, recording the neighbors of phase 0. Each has size at most two: size three would give a square. An orbit with one fixed neighbor already has that common neighbor for every pair of its three sites, so every moved link incident to it has weight at most one. For an orbit without a fixed neighbor, phases 0 and 1 must have exactly one common neighbor, necessarily in a weight-two link. Every weight-two offset set supplies exactly one such common neighbor (its two nonzero ordered differences are $+1$ and $-1$). Therefore:

* The weight-two links form a perfect matching on the **900 remote orbits**, with exactly **450 links**.
* Each contributes one induced six-cycle: $K_{3,3}$ minus a perfect matching. These 450 cycles partition the 2,700 remote vertices.
* Choose phase origins so the missing offset of each double link is zero; this can be done independently because the double-link support is already a matching. Every other occupied moved link has weight one, with **29,790** such links.

This gives an exact shape constraint before any phase search; it depends on the fixed Petersen, not on the particular affine mask coordinates. For a spectral check the equitable quotient has size 1,090, zero diagonal, and eigenvalues $57^1,7^{577},(-8)^{512}$. Each of the two nontrivial phase Fourier blocks has size 1,080, zero diagonal and eigenvalues $7^{576},(-8)^{504}$. The multiplicities follow from the Moore identity, absence of edges inside orbits, and trace zero. In particular the 450 cycles are a forced matching of quotient rows, not a choice of 450 arbitrary cycles that could overlap. This reduces a restricted completion search and does not prove it feasible.

## 3. The 19-cell sector has two types and two path counts

Read the 19-cell board as $\mathbb F_{19}$ with 60-degree rotation equal to multiplier 8. A translation-invariant orientation that this rotation takes to its converse is invariant under multiplier $8^2=7$, whose subgroup is $H=\{1,7,11\}$. Write the six nonzero cosets as $2^jH$, $j\bmod6$. A rule must pick one of each antipodal pair ($8=2^3$ and $-1$ is in that coset). The eight picks consist of two alternating triples and six consecutive triples of cosets. Multiplication by 2 is transitive on each family. The two resulting tournaments are nonisomorphic: the alternating (Paley) rule has four common out-neighbors at every pair, while the nine outgoing-difference classes of an interval rule give 3, 4 and 5, each three times.

| Difference set | Ordinary Hamiltonian paths | Directed Hamiltonian cycles up to starting point |
|---|---:|---:|
| Paley: $1,4,5,6,7,9,11,16,17$ | 1,172,695,746,915 | 34,358,763,933 |
| Coset interval: $1,2,3,4,6,7,9,11,14$ | 1,167,595,581,285 | 34,138,379,589 |
| Ordinary interval $1$–$9$ (outside the geometric family) | 1,184,212,824,763 | 34,841,356,485 |

The exact subset recurrence fixes 0 as starting vertex and counts all directed spanning paths by endpoint. Multiply the path sum by 19 (translations), but only sum endpoints with an arc to 0 for the cycle count, without the factor 19. For the exact integer implementation the number of partial paths with fixed start and end is at most $17!<2^{53}$, and the displayed outputs are also below $2^{53}$. The last row is the previously larger candidate from the [extremal table](../../../06-writeups/research-document-for-mathematicians.md#L265). Thus Paley maximizes both counts **within the eight geometric rules only**.

Run **node replay.js** for the translations and the fixed triples, the eight-rule classification, the common out-neighbor counts, and the path/cycle calculations.
