# Kakeya flip faces: the first visible bit of a joint tournament move

The [shared-port study](../square_sum_hn_keller_common_ports_20261202/README.md) tests a set of contacts while keeping their actual positions. The older [quadratic Kakeya carrier](../../../01-canon/theorems/THM-4235-finite-four-dimensional-torus-kakeya-quadratic-carrier.md) gives examples in which directions agree but affine placements behave very differently. The present question is what can be certified **on every translate** of a carefully enlarged tournament flip face. This uses the mechanism behind [Dvir's finite-field Kakeya argument](https://arxiv.org/abs/0803.2336): a highest-degree coefficient along a direction does not know the basepoint. Over the binary orientation cube the probes are coordinate flats, not Euclidean needles.

## The first nonzero bit

Fix a reference direction for every unordered pair of an \(n\)-element set, \(n\ge3\). A nonempty set \(S\) of pairs specifies one physical mixed flip test. Write \(\Delta_S f\) for the alternating sum over all \(2^{|S|}\) orientations of those pairs with outside orientations fixed. Write \(\nu_S(f)=\min v_2(\Delta_S f)\) over all outside assignments, with \(v_2(0)=\infty\). Let \(H\) be the number of Hamiltonian paths, \(C\) the number of Hamiltonian cycles modulo cyclic rotation, \(\ell\) the largest odd integer at most \(n\), and \(v(S)\) the number of vertices touched by \(S\).

| Flip set \(S\) | \(\nu_S(H)\) |
| --- | ---: |
| Linear forest with \(v(S)\le\ell\) | 1 |
| Linear forest touching all vertices of even \(n\), with at least one odd-order component | 2 |
| All other sets | \(\infty\) |

A linear forest has disjoint path components. The second row has at least two odd-order components by parity, each of order at least three since all vertices are touched. The table refines the [earlier forest versus perfect matching dichotomy](../chanpak_matching_parity_faces_20261122/README.md) by giving the exact first bit that can see each permitted test.

For cycles the answer is different: \(\nu_S(C)=0\) for **every** linear forest. An entire undirected spanning cycle has \(\nu_S(C)=1\) when \(n\) is even and \(\infty\) when \(n\) is odd. All remaining sets give \(\infty\).

### Proof from cycle packing

Represent a count as its multilinear polynomial in orientation bits \(x_e\in\{0,1\}\) over the integers. An unoriented simple cycle \(Q\) of length \(j\) contributes its indicator \(I_Q\) that one of the two cyclic directions occurs. The indicator is a sum of two products of factors \(x_e\) or \(1-x_e\). The full edge coefficient cancels for odd \(j\). Every coefficient indexed by all but one edge of \(Q\) is \(\pm1\), since just one of the products has constant term 1 in the omitted edge factor. Over \(\mathbb F_2\) the full coefficient cancels for even \(j\) as well.

By the [Grinberg–Stanley Rédei–Berge identity](https://arxiv.org/abs/2307.05569),
\[
H=\sum_{\mathcal Q}2^{|\mathcal Q|}\prod_{Q\in\mathcal Q} I_Q,
\]
where the sum uses vertex-disjoint packs of unoriented odd simple cycles, including the empty pack. In each term, any monomial in the support is a linear forest with each path lying wholly in one cycle. If \(S\) touches all vertices and all its components have even order, no odd cycle can contain a union of such components covering its vertices; hence no pack term can contain \(S\). This proves the universal zero cases.

For \(v(S)\le\ell\), extend \(S\) to a single path \(F\) on \(\ell\) vertices by concatenating component paths and, as needed, isolated vertices. In \((H-1)/2\bmod2\) the coefficient of \(F\) is one: its unique one-cycle source closes the two endpoints. All remaining terms have degree at most \(\ell-1\). For the second row, divide the components into two groups of odd total order, by taking one odd component and everything else. Concatenating within each gives a spanning two-path forest \(F\) with \(n-2\) edges. No one-cycle term contains \(S\), and modulo eight only two-cycle terms matter for \(\Delta_S H\). The top coefficient of \(F\), after division by four and reduction modulo two, is one: a two-cycle source must close each of the two paths separately. Its degree bound follows from the loss of one edge per odd cycle. In both cases a nonzero coefficient gives a nonzero function on the Boolean cube by multilinear interpolation.

For \(C=\sum_{Q\text{ spanning}}I_Q\), the same top-coefficient argument over \(\mathbb F_2\) extends any linear forest to a spanning path, then closes it uniquely. A full cycle contributes only from its own indicator and has integer top coefficient zero or \(\pm2\) according to its parity. No other support is possible.

## A parallel-flat certificate with freely pinned outside arcs

In each finite row for \(H\), use the forest \(F\) constructed above. Pin every arc outside \(F\) arbitrarily. Now vary just the \(d=|F|-|S|\) added arcs. Among these \(2^d\) assignments, an **odd** number gives the first visible bit of \(\Delta_S H\) equal to one. The normalized derivative polynomial on those added arcs has coefficient one on their product for every pinning: any term involving an additional pinned arc would have degree above the top bound. Summing the function over the whole flat over \(\mathbb F_2\) extracts just that product coefficient. For cycle-count parity the same statement uses a spanning path \(F\).

This certifies at least a \(2^{-d}\) fraction of outside assignments; it also works with a directed Hamiltonian spine kept fixed whenever a suitable \(F\) avoids its prescribed arc coordinates. The continuation to the [planar Keller unit-line test](../square_sum_hn_keller_common_ports_20261202/README.md) is exact at the level of polynomial restrictions: there, sufficiently many contacts on one line force a polynomial identity, whereas here an odd aggregate cannot disappear upon translating one flat. For Hadwiger–Nelson the same note's spindle gives the corresponding caution: separate nonempty tests, even for every outside pinning, do not supply an intersection of two prescribed success sets.

A practical new prune for inverse searches: if a physical joint test covers the entire even-order board with a linear forest having at least one odd-order component, a nonzero response can be forced mod eight, **never** mod four. At \(n=6\), the ninety disjoint pairs of three-vertex paths actually have mixed response \(\pm4\) for every pinning. Here the two indicated odd cycles are forced as the only contributing pack and the two broken closure coefficients are \(\pm1\). The independent exhaustive replay covers all arc sets through \(n=6\). It finds 840 first-bit and 90 second-bit path probes at order six, and 1,485 odd-response and 60 even nonzero cycle-response probes. The replay enumerates permutations directly and never uses the cycle-pack formula.

These results concern signed alternating sums, not a guarantee of a one-arc move of absolute gain two at a requested height. In particular they do not fill any Chan–Pak target or re-open the all-orders obstruction to a shared 25 board in the \(23\to25\to27\) walk. The next construction test is to find two such forests over a *common pinned interface* whose two residue-success sets meet, then retain the actual endpoint heights.
