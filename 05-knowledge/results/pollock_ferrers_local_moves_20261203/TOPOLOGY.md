# Topology of the 180 exceptional octahedral fibers

For a target $N$, a row alphabet $D$ of positive denominations and a budget $k$, form the simplicial complex $K_D(N,k)$. A set of distinct denominations is a face when all of them occur together in **one** sum of $N$ using at most $k$ rows from $D$. Multiplicities count toward the budget. Zero padding contributes no vertex. Each valid diagram spans a simplex on its support. This rule distinguishes three pairwise co-occurrences from a genuine three-way co-occurrence.

**FINITE-EXACT.** The sample consists of all 180 known octahedral five-row exceptions up to 11,579. Of these, 168 have minimum budget six and 12 have minimum seven. The prior certificate identifies the sample. Here we compute its support complexes, including the five-tetrahedral complex on the **same heights**. [Prior exception and zero-slot classification](../chanpak_packets_octahedral_20261203/OCTAHEDRAL.md).

| Complex on the 180 heights | Disconnected | Nonzero $H_1$ | Nonzero $H_2$ | Nonzero $H_3$ | Total Betti ranks $(\beta_0,\beta_1,\beta_2,\beta_3)$ |
| --- | ---: | ---: | ---: | ---: | --- |
| Octahedral, minimum budget | 7 | 54 | 4 | 0 | $(187,145,7,0)$ |
| Octahedral, at most seven rows | 2 | 45 | 66 | 4 | $(182,58,697,9)$ |
| Tetrahedral, at most five rows | 4 | 151 | 30 | 0 | $(184,921,47,0)$ |

Coefficients are $\mathbb F_2$, and $\beta_0$ counts connected components. All higher Betti numbers vanish on this sample. Among the twelve heights actually requiring seven rows, **eleven complexes are cones** because one denomination belongs to every maximal support. The remaining height is **309**, with maximal supports

$$
\{1,6,44,85\},\qquad \{1,19,231\},\qquad \{6,19,44,146\}.
$$

Each pair meets in a simplex and the triple intersection is empty. Their union is homotopy equivalent to the boundary of a triangle by the nerve theorem. The loop $1,6,19,1$ represents its fundamental class.

## What the seventh row changes

At each height the minimum-budget complex includes into the seven-row complex. The following sums of ranks measure what survives under these specific maps.

| Degree | Rank at minimum | Image rank | Rank killed | Rank born |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 187 | 181 | 6 | 1 |
| 1 | 145 | 7 | 138 | 51 |
| 2 | 7 | 5 | 2 | 692 |
| 3 | 0 | 0 | 0 | 9 |

At **194**, the minimum-budget complex has trivial $H_1$. Its three diagrams are $(1,1,1,1,44,146)$, $(1,1,19,44,44,85)$ and $(6,6,6,6,85,85)$. The only additional diagram is $(6,6,6,44,44,44,44)$. It adds the edge $6$–$44$, closing the cycle $6,44,85,6$. The indicator of that edge is a cocycle since no triangle contains it. Its pairing with the cycle is one. This is the first seven-row $H_1$ in the sample.

At **494**, the cycle $1,6,146,1$ has the opposite behavior. At six rows its triangle boundary is a simplicial retract. Fix those three vertices, send $44$ to $6$, and send all other denominations to $1$. In the seven-row diagram $(1,6,6,19,85,146,231)$ those three denominations occur together, giving an explicit filling.

At **417**, the first seven-row $H_2$ in the sample contains a tetrahedron boundary on $\{1,19,85,231\}$. All four triangular faces occur. A retraction fixes these four vertices and sends $6\mapsto1$, $44\mapsto85$, $146\mapsto1$. The five maximal supports map to proper faces, certifying a sphere class over the integers as well.

At **3507** a seven-row complex first has $H_3$ in the sample. The boundary of the four-simplex on $\{1,6,44,146,2255\}$ is a retract. Fix its five vertices, send $19\mapsto6$ and $891\mapsto44$, and send every other vertex to $1$. Every four-color face of the proposed boundary occurs, and the checker verifies that no complete support maps onto all five colors. At **11,579**, the positive-degree Betti ranks change from $(15,1,0)$ to $(0,77,5)$, with zero induced map in every positive degree.

For comparison, without the five-row exception filter the first seven-octahedral loop is already at **25**. Its three diagrams are $6+19$, $1+4\cdot6$ and $6\cdot1+19$, the three edges of an unfilled triangle. In the unrestricted sequence the first seven-octahedral heights with $H_2,H_3$ are 192 and 954. The first five-tetrahedral $H_1,H_2$ occur at 14 and 262. A nontrivial cycle by itself does not characterize a budget exception.

## Reproduction

Run **python3 topology_check.py** in this directory. The script enumerates sorted diagrams, closes every support under subsets and row-reduces all simplicial boundary operators over $\mathbb F_2$. For $K\subset L$, its induced image rank in degree $d$ is

$$
\dim Z_d(K)-\operatorname{rank}\partial_{d+1}^L
+\operatorname{rank}(\pi\partial_{d+1}^L),\qquad
\pi:C_d(L)\longrightarrow C_d(L)/C_d(K).
$$

Indeed the kernel of $\pi$ on boundaries in $L$ is exactly the subspace of those boundaries lying in $C_d(K)$, hence in $Z_d(K)$. This distinguishes classes that survive from unrelated classes of the same dimension. The checker also verifies the five explicit retractions and the unrestricted first heights directly.
