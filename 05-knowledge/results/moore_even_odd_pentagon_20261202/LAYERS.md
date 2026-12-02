# Which pentagon layers have an odd automorphism?

**PROVED.** Fix any pentagon in a diameter-two Moore graph of odd degree $d\ge3$. Write $q=d-2$. Its outside neighbors induce a union of cycles, of lengths $5\ell$ for a partition of $q$ into parts $\ell$. Keep the pentagon and any selection of whole cycles together with their spokes. If the selected parts sum to $t$, this induced graph is orientation-even exactly when $t$ is odd. This tests the full automorphism group of the unmarked graph. At degree 57 the complete first neighborhood has 280 vertices, 555 edges and even orientation character. Both the central pentagon and the 275-vertex boundary separately have odd automorphisms.

## Proof

Index the central sites $c_i$ modulo five in cyclic order. The Moore rules give a perfect matching between the outside neighbors of $c_i$ and those of $c_{i+2}$, with no other boundary edges. Following these matchings once around the pentagram gives a permutation of $q$ symbols. A permutation cycle of length $\ell$ lifts to a physical cycle of length $5\ell$. Label its vertices $x_k$ modulo $5\ell$ so that its spoke runs to $c_{2k}$. The finite multiset of lengths completely describes the layer and the spokes. [Prior matching and fixed-point theorem](../moore_pentagon_leave_20_640_20261130/README.md)

Orient the central cycle in increasing $i$, each lifted cycle in increasing $k$, and every spoke away from the center. For $t\ge2$ the five central vertices have degree $2+t$ and all remaining vertices have degree three. Every automorphism therefore acts on the central cycle by a rotation or reflection. The spoke labels force the same choice of direction on every boundary cycle, including ones exchanged by the automorphism. A rotation preserves all edge directions. A reflection reverses exactly the five central edges and the $5t$ boundary edges. Such a reflection always exists: use $c_i\mapsto c_{-i}$ and $x_k\mapsto x_{-k}$ on every cycle. Its character is $(-1)^{5(1+t)}$. This proves the assertion when $t\ge2$. At $t=0$ the pentagon itself is odd. At $t=1$ the graph is the Petersen graph. Its 120 automorphisms all have positive character, including those moving the designated pentagon. [Ten-vertex proof and exact certificate](TILES.md)

With the spokes removed, each individual cycle can be reflected while fixing every other component. An odd cycle gives an odd reflection. Any disjoint union of even cycles is orientation-even, by orienting each coherently and permuting equal-length components with consistent references. As $q=55$ is odd, at least one boundary cycle has odd length. The spokes are the specific incidences that force the central and boundary reversals to occur together. Every selected assembly has $5+10t$ edges, always odd.

## Equal numbers in a defined local family

Suppose the boundary permutation has $m_\ell$ cycles of length $\ell$. At a fixed central pentagon, taking the complementary selection of whole boundary cycles sends $t$ to $55-t$. It pairs induced graphs of opposite orientation parity and respective orders $5+5t$ and $5+5(55-t)$. Their orders sum to 285. It gives equal counts in two different counting conventions.

* Counting vertex subsets, exactly $2^{\sum m_\ell-1}$ assemblies have each parity.
* Counting distinct unlabelled graph types, exactly $\frac12\prod_\ell(m_\ell+1)$ have each parity. A selection has multiplicity vector $a_\ell$. Its type determines this vector, because the degrees recover the central cycle for $t\ge2$, and the remaining component lengths then recover every $a_\ell$. The cases $t=0,1$ have distinct orders and unique types. Complementation acts on type vectors by $a_\ell\mapsto m_\ell-a_\ell$.

The same proof gives equal counts for any odd $q$. For even $q$ this particular complement operation preserves orientation parity. This local equality concerns assemblies of varying orders. Royle and coauthors count graph types and tournament types at each fixed order. The two equalities have different objects and proofs. [Equinumerosity theorem](https://doi.org/10.1007/s10801-022-01197-0)

## Which rotations lift with their original order?

The full symmetry group of the layer with the central pentagon marked has order
$$
  10\prod_\ell \ell^{a_\ell}a_\ell!.
$$
Indeed its action on the base surjects onto the dihedral group of order ten. Rotation by two sites lifts by $k\mapsto k+1$ on every outer cycle; reflection lifts as in the proof above. The kernel permutes equal-length components and can shift each by any multiple of five, giving exactly the displayed factors. This also counts the unmarked group when $t\ge2$. At $t=1$ forgetting the mark increases its order from ten to 120.

**PROVED.** A base rotation through two sites admits a lift of order five if and only if $a_\ell$ is divisible by five for every $\ell$ divisible by five. In particular, 284,091 of the 451,276 abstract cycle types on 55 sheets are excluded as soon as a construction requires an actual order-five automorphism rotating this pentagon.

An order-five lift permutes components of a fixed length in orbits of size one or five. On a preserved $5\ell$-cycle it must be $k\mapsto k+r$ with $r\equiv1\pmod5$. Its fifth power is the identity precisely when $\ell\mid r$. Such an $r$ exists precisely when $5\nmid\ell$. Every remaining component must therefore belong to a five-component orbit. Conversely, group the obstructed components in fives. Map each component to the next by adding 1 to its coordinate on the first four transitions and adding $-4$ on the last. Each shift is 1 modulo five and the sum is zero, so the lift has order five. On each unobstructed component use a multiple of $\ell$ congruent to 1 modulo five.

This condition is also exactly the cycle-type criterion for the boundary permutation to be a fifth power. A cycle of a permutation splits under its fifth power into five equally long cycles if its length is divisible by five, and otherwise stays a single cycle of the same length. The generating function for admissible types is therefore
$$
 \prod_{5\nmid\ell}(1-z^\ell)^{-1}\prod_{5\mid\ell}(1-z^{5\ell})^{-1}.
$$
At degree 55 in this series the coefficient is 167,185. These are abstract matching-layer counts. Extension of a layer motion across the other 2,970 vertices remains a separate condition. A single 55-sheet cycle is an explicit hostile example: its central pentagon rotates in the layer, but every lift of this rotation has order divisible by 25. The [layer replay](layer_check.py) verifies the character on explicit oriented graphs, checks the fifth powers of every permutation through eight symbols, and computes both partition coefficients.

## Vertex-rooted parity and the full graph

There is a different cancellation at a vertex $v$. The $d$ neighbors of $v$ are branch parents, each with a set of $d-1$ leaves. Each pair of leaf sets is joined by a perfect matching. Orient tree edges away from $v$, and orient all edges between any two branches coherently by an arbitrary reference order on the branch labels. Every automorphism fixing $v$ permutes branches. Every reversed branch pair contributes $d-1$ reversed edges. Therefore every automorphism fixing any vertex has positive character when $d$ is odd. This applies to any collection of whole branches in the rooted model. In a partial chart with some matching edges omitted, the character of any root-preserving automorphism equals its induced character on the graph of branch pairs carrying an **odd** number of surviving edges. This follows by the same orientation count. A symmetry of that smaller graph affects the original character only when it lifts through the actual matching maps. [Rooted matching chart](../moore57_switching_flags_20261124/TRANSPORT.md)

**CONDITIONAL on existence, the entire degree-57 Moore graph is orientation-even.** The classical fixed-point theorem states that an involution in its automorphism group would have fixed subgraph $K_{1,55}$. Any even-order automorphism commutes with the involution that is a power of it, hence fixes the unique center of this star. The rooted argument gives positive character. Odd-order automorphisms have positive character because their orders are odd and the character has values in $\{1,-1\}$. This argument needs only the classical fixed-subgraph theorem. Ishida's stronger preprint result excludes involutions altogether and gives the same conclusion immediately. [Higman–Makhnev–Paduchikh fixed-point theorem and its sources, §2.2](https://arxiv.org/html/2606.29183v2#S2.SS2) · [Makhnev and Paduchikh](https://www.mathnet.ru/eng/al212) · [Ishida, Theorem 1.1](https://arxiv.org/html/2606.29183v2#S1)

The whole graph would have 92,625 edges, so its even type would index a nonzero line in the invariant tournament Fourier space at that degree. Global tournament converse acts by minus one on that line. The same holds for every even layer above because its number of edges is odd. A bare pentagon's orbit contributes zero to the one-tournament invariant space. [Repository Fourier grading](../a000568_fourier_metagraph_spectrum_20261202/README.md)
