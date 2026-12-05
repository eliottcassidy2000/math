# Tetrahedral XOR atoms for a fixed Hamiltonian tiling

This extends the [four-class reciprocity square and offset gate](../chanpak_reciprocity_pentagon_gate_20261205/README.md) and the [Fano/ABC Ferrers analysis](../chanpak_fano_ferrers_gain_triangle_20261205/README.md). Triangle signs and the switching criterion are the classical oriented-two-graph construction; see [Peter Cameron](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v7i1r38). The observation model here keeps the Hamiltonian order fixed: the aim is to reconstruct the **labeled tiling**, not just the isomorphism class.

## Two triangle measurements

Fix the directed path \(0\to1\to\cdots\to n-1\), and for \(i<j\) put \(x_{ij}=1\) for a backward arc, so \(x_{i,i+1}=0\). Distinguish
\[
p_{ijk}=x_{ij}\oplus x_{jk}\oplus x_{ik}
\quad\hbox{and}\quad
c_{ijk}=[x_{ij}=x_{jk}\ne x_{ik}].
\]
The first is the triangle's orientation parity relative to the vertex order; the second reports actual intransitivity. XORing the four \(p\)'s on any tetrahedron gives zero, since each edge appears twice. Thus a four-vertex atom carries three free face bits and one check bit.

There is a direct triangular sweep using only the path: the adjacent-face measurements \(p_{i,i+1,j}\) give
\[
x_{ij}=\bigoplus_{s=i}^{j-2}p_{s,s+1,j}.
\]
Equivalently, using vertex 0 as root, the \(\binom{n-1}{2}\) root faces \(p_{0ij}\) are free coordinates. Recover \(x_{0j}\) successively using \(x_{01}=0\) and \(x_{0,j+1}=x_{0j}\oplus p_{0,j,j+1}\), then obtain all chords using the remaining root faces. The probe count is minimal for unrestricted parity-only recovery by information count.

At \(n=4\), writing the free chords as \(a=x_{02},b=x_{13},d=x_{03}\), the cyclic-face vector in order \(012,123,013,023\) is
\[
(a,b,(1-b)d,(1-a)d).
\]
This exposes the lost bit: when \(a=b=1\), \(d\) can take either value without changing any cyclic face. The two boards are even isomorphic, both strong; one ordered XOR probe, for instance \(p_{013}=b\oplus d\), resolves the ambiguity. The eight labeled tilings are not the same thing as the four unordered isomorphism classes.

## A recursive disjoint assembly, exactly at powers of two

At \(n=2^r\), identify nonroot vertices with the nonzero vectors of \(\mathbb F_2^r\). Partition the root-face coordinates by the lines \(\{u,v,u+v\}\). Each line owns the three root faces in the tetrahedron \(\{0,u,v,u+v\}\). Its fourth face is their XOR. Since each pair occurs on just one line, all payloads are independent. There are
\[
\frac{(2^r-1)(2^r-2)}{6}
\]
three-bit atoms: one at \(n=4\), seven (the Fano lines) at \(n=8\), then 35, 155, 651. This partitions coordinates, not the physical vertices, which are shared.

To grow a layer, take a codimension-one hyperplane \(H\) and its other coset. Keep all old atoms. Pair any two points of the other coset and use their sum in \(H\) as the third point. Equivalently each \(h\ne0\) in \(H\) matches the coset to itself by translation \(u\mapsto u+h\). Those matchings own every new pair exactly once. For an arbitrary order \(n=2^r+s\) with \(0\le s<2^r\), taking only \(s\) points of the new coset gives \(\binom{s}{2}\) new triple atoms and \(s(2^r-s)\) single-face leftovers. No two-face atom is needed in this truncation.

If all triangle parities are supplied, the global code is stronger than a single atom. Its minimum Hamming distance, for \(n\ge3\), is exactly \(n-2\). From a changed face, each outside vertex needs a changed face on the same tetrahedron, and the resulting groups of faces are disjoint. A single chord flip attains equality. This gives a local decoder: vote with the direct face and its \(n-3\) XOR predictions from other tetrahedra. The disjoint votes correct \(\lfloor(n-3)/2\rfloor\) adversarial face errors or \(n-3\) erasures. This uses the redundant full-face stream, not the minimal probe basis.

## Quadratic reciprocity is a rank-one edge twist

For pairwise coprime positive odd labels \(P_i\), let \(a_i=(P_i-1)/2\bmod2\). Multiplying addresses adds these bits by XOR. On each edge \(i<j\), exchanging which of the two addresses is numerator and denominator changes the Jacobi-symbol bit by \(a_i a_j\), by [quadratic reciprocity](https://dlmf.nist.gov/27.9). The induced parity change is
\[
p_{ijk}\longmapsto p_{ijk}\oplus a_i a_j\oplus a_i a_k\oplus a_j a_k.
\]
That correction is the majority of \(a_i,a_j,a_k\). It preserves the tetrahedral check but need not preserve the current parity state. In fact, for \(n\ge3\), reciprocity is a mere vertex switch iff at most one \(a_i=1\), and is a vertex switch followed by global converse iff at most one \(a_i=0\). In between it genuinely changes the oriented two-graph, even up to converse. This classifies the correction, not the individual Jacobi symbols.

If both bit types occur at least twice, its face-change pattern determines the two sides of the split: two vertices have different flags iff some common pair of other vertices makes their two majority readings differ. In this case the common pair can be chosen to have one flag of each type. The majority value on any triangle then fixes which side is 1. Thus in the nondegenerate cases the quadratic reciprocity correction itself is recoverable from the triangle XOR data.

## Snapping the tiling using cyclic faces first

Read chords in increasing span. For \(x_{ij}\), find an intermediate vertex \(k\) with \(x_{ik}=x_{kj}\). Both short chords are already known; if such a \(k\) exists, \(c_{ikj}\) determines \(x_{ij}\). If no such \(k\) exists, use one signed query, for example \(p_{i,i+1,j}\). Call such an interval blocked. This is a local constructive decoder, not a claim that future cyclic faces could not resolve the chord by a different algorithm.

**Sharp worst case for this sweep.** Put each blocked interval \((i,j)\) at the edge \((i,j-2)\) of a graph on \(n-2\) vertices. This graph is triangle-free. If \(a<b<c\) formed a triangle, blocking \((a,b+2)\) would force \(x_{a,b+1}=1\), because \(x_{b+1,b+2}=0\). Blocking \((b,c+2)\) would force \(x_{b+1,c+2}=1\) for the same reason at its left edge. Then \(b+1\) resolves \((a,c+2)\), contradiction. Mantel gives at most \(\lfloor(n-2)^2/4\rfloor\) signed queries. Sharpness: split the original vertices into an initial set \(L\) of size \(s\), two buffer points \(s,s+1\), then a terminal set \(R\). Put backward bits only on \(L\)-to-\((s+1)\), \(L\)-to-\(R\), and \(s\)-to-\(R\) pairs. Every \(L\)-to-\(R\) interval is blocked; choosing \(s=\lfloor(n-2)/2\rfloor\) attains the bound.

**Exact mean for uniform labeled tilings.** An interval of span \(d\ge3\) has \(d-1\) split tests, using disjoint pairs of bits, each with at least one free fair bit. Blocking has probability \(2^{-(d-1)}\); span 2 is never blocked. The expected number of signed queries is
\[
\sum_{d=3}^{n-1}(n-d)2^{-(d-1)}=n/2-2+2^{-(n-2)}\qquad(n\ge3).
\]
This is a bound on the adaptive protocol's cost, not on the true optimal count of additional observations.

Adaptivity matters. For any chord of span at least three, the other arcs can be arranged to make its two endpoints a module: each third vertex sees the two endpoints alike. This is compatible with the pinned path, because no vertex is adjacent along the path to both endpoints of such a chord. Flipping only that chord changes no cyclic triangle. A fixed set of signed probes therefore needs to cover every such chord; since each triangle covers at most three, the nonadaptive supplement requires at least \(\lceil\binom{n-2}{2}/3\rceil\) probes. This does not apply to sets chosen after the cyclic measurements.

Finally, even the isomorphism type of every induced subtournament with its vertex subset identified need not specify the labeled tiling. In each of \(\lfloor n/4\rfloor\) ordered four-vertex blocks, take the two strong tilings just above with \(a=b=1\) and free \(d\); orient all interblock arcs forward. All restrictions to each block have the same isomorphism type on each named subset, hence so do all restrictions of the ordered join. There are \(2^{\lfloor n/4\rfloor}\) different tilings consistent with that entire data set. This is only a labeled ambiguity, not an example of different isomorphism classes with identical full induced data. The broader cyclic-triangle reconstruction problem is studied in [Boussaïri, Ille, Lopez and Thomassé](https://doi.org/10.1016/S0012-365X(03)00244-9).


## What the intransitivity table determines even when the tiling is ambiguous

[Boussaïri, Ille, Lopez and Thomassé, Theorem 2](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf) show that two tournaments with the same labeled cyclic triples differ by inversions of modules: vertex sets whose outside comparisons are uniform. This gives a direct **path and cycle certificate**. For a module inversion, take a Hamiltonian path and reverse every maximal consecutive run of vertices in the module. Each run's internal edges reverse, while its two boundary comparisons still work because the outside vertices see the whole module the same way. Repeating the move is the inverse bijection. For a directed cycle do the same with cyclic runs, reversing the entire cycle if it lies in the module. The map also works for restrictions to any named vertex subset, since restrictions of modules are still modules. Applying it separately on each path of a path cover preserves the ordered list of vertex supports.

Consequently the entire labeled cyclic-triple table determines **all unrooted Hamiltonian path and directed Hamiltonian cycle counts on named subsets**, and the path-cover signatures used in the tournament composition grammar, even though it need not determine the arc tiling. It need not preserve a selected start or finish. In the indecomposable case the same paper gives uniqueness up to global converse; the known directed Hamiltonian order rules out the converse. Thus for indecomposable tournaments zero extra signed queries are information-theoretically needed, even if the elementary sweep asks some.

**A no-go for an offset-only single flip that preserves every cyclic triangle.** A single arc flip preserves all cyclic triangles in its core \(S\) iff its endpoints are a two-vertex module: otherwise a vertex seeing them differently gains or loses a cyclic triangle. In the [prefix-plus-suffix construction](../chanpak_reciprocity_pentagon_gate_20261205/README.md), write \(b_i\) for the weighted number of before/after allocations ending just before the apex at \(i\), without testing the comparison to the apex. Thus the suffix channel \(B\) sums the \(b_i\) over vertices beating the apex. If the module arc points \(i\to j\), then \(b_j>b_i\). Contributions from subsets containing exactly one of \(i,j\) pair off by label transposition. For subsets containing both, transpose the two vertices in each path ending at \(i\); they were necessarily nonadjacent, so this injects into paths ending at \(j\). The subset \(\{i,j\}\) gives strictness, since the complementary tournament has a Hamiltonian path (with the empty complement counting as one). Reversing the module arc interchanges the two weights and leaves the other weights unchanged. If the apex distinguishes them, \(B\) changes. If it does not, the whole marked suffix is isomorphic and its offset is unchanged. So a pure single-arc offset under those boundary conditions must change the core's intransitivity somewhere; choosing a cyclically invisible arc cannot close the gate.
