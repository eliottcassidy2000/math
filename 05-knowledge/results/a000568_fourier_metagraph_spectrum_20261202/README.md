# A000568 is the dimension of a graded arc-flip spectrum

A way to recover several tournament sequences at once without producing tournament representatives. The starting point is the classical [A000568](https://oeis.org/A000568) cycle-index count and [Royle et al.'s equality with even graphs](https://link.springer.com/article/10.1007/s10801-022-01197-0). Here “even” means Andersson's orientation-sign condition, **not** even vertex degrees and **not** necessarily an even number of edges. The new viewpoint grades that graph count by edge number, interprets the grading as exact arc-flip spectral multiplicities, and gives a sharp stabilization law.

## Fourier coordinates rather than tournament representatives

Fix n vertices, N=binom(n,2) unordered pairs, and a reference orientation on each pair. Write a labelled tournament as a sign vector \(x\in\{\pm1\}^N\). Fourier characters \(\chi_F(x)=\prod_{e\in F}x_e\) are indexed by undirected edge sets F, and vertex permutations act by permuting these characters with extra signs from reversed reference orientations. For a graph F fixed by a permutation, the extra sign is the parity of its edge reversals. Changing reference orientations leaves this stabilizer sign unchanged.

Take the subspace of functions invariant under relabelling. Within the signed Fourier span of one graph isomorphism class, the invariant dimension is one if every graph automorphism has positive sign and zero otherwise: propagate one coefficient along the orbit; negative stabilizer sign forces it to equal its own negative. Consequently the graph classes with positive stabilizer sign index a natural decomposition of invariant function space into lines. This gives a linear explanation of the total count, not an actual bijection between even graphs and tournaments.

Let \(e_{n,k}\) count these even graph classes with k edges, and let \(E_n(z)=\sum_k e_{n,k}z^k\). Then:
* \(E_n(1)\) is A000568.
* \(E_n(-1)\) is the number of self-converse classes: global reversal permutes the tournament-class basis with that trace, while in Fourier coordinates it is \((-1)^k\).
* The converse-merged metagraph has \(\sum_{k\ {\rm even}}e_{n,k}\) nodes. The number of non-self-converse pairs is \(\sum_{k\ {\rm odd}}e_{n,k}\). These are dimensions of the plus and minus spaces, not a class-by-class assignment.
* The multiplicity-weighted arc-flip operator \(Qf(T)=\sum_e f(T^e)\) has eigenvalues \(N-2k\) of multiplicity \(e_{n,k}\). For a single flip the character gets a minus sign precisely when the edge is in F. Its matrix in the class basis counts all physical arcs leading from a representative to each class, including loops and multiplicities. This is **not** the blue/black tiling-complement operator. The actual walk that flips exactly r distinct arcs in one step has, in the same basis of eigenspaces, eigenvalue \([t^r](1-t)^k(1+t)^{N-k}\).
* These eigenspaces give closed-walk counts without building the quotient graph: \(\operatorname{tr}(Q^\ell)=\sum_k e_{n,k}(N-2k)^\ell\). The twisted trace with the converse operator inserted counts the weighted walks ending at the converse of their initial class, and inserts \((-1)^k\) in that sum.

The first nonempty Fourier level is k=2 (the sole even two-edge graph is a two-edge path, plus isolated vertices). Hence the random uniform single-flip walk has second-largest eigenvalue \(1-4/N\) for n≥3, and the same holds after merging converses. For n≥4 the first odd level is k=3: the three-edge star is even, while a triangle, a three-edge path, or a component consisting of one edge has a negative stabilizer. Thus the largest converse-odd eigenvalue of Q is N−6. These are ordered eigenvalues, not absolute-value mixing bounds.

## A signed polynomial per integer partition

For a list of cycle lengths \(\lambda=(a_1,\ldots,a_s)\) of a vertex permutation and its usual centralizer size \(z_\lambda=\prod_i i^{m_i}m_i!\), the formula is
\[
 E_n(z)=\sum_{\lambda\vdash n}\frac1{z_\lambda}
 \prod_i (1+z^{a_i})^{\lfloor(a_i-1)/2\rfloor}
 \prod_{a_i\ {\rm even}}(1-z^{a_i/2})
 \prod_{i<j}(1+z^{\operatorname{lcm}(a_i,a_j)})^{\gcd(a_i,a_j)} .
\]
Proof: average the traces degree by degree, the projector onto invariant functions. A chosen edge orbit of length l gives either \(+z^l\) or \(-z^l\) according as the permutation, carried around that orbit, returns the endpoints in order or swaps them. Only antipodal pairs inside even vertex cycles give minus, with orbit length \(a_i/2\). Different vertex cycles give the gcd/lcm factors. At z=1 the even vertex cycles vanish and the standard A000568 formula returns. Truncating each factor at degree k computes the low levels without ever expanding the full polynomial or seeing a tournament.

For example
\[
 E_5(z)=1+z^2+z^3+4z^4+z^5+3z^6+z^8.
\]
The coefficients sum to 12, the signed sum is 8, and the plus/minus dimensions are 10 and 2. This recovers the class counts seen in the size-five tiling work, now with a different statistic that also predicts how the class quotient responds to physical flips.

## Split the tournament sequences without generating strong tournaments

Write \(A(x)=\sum_n E_n(1)x^n\), \(S(x)=\sum_n E_n(-1)x^n\), with constant terms one. The strongly connected components of a tournament are totally ordered by their intercomponent arcs. If \(B(x)\) counts nonempty strongly connected classes, their ordered-word grammar gives \(A(x)=1/(1-B(x))\). Converse reverses the word and takes the converse of every block. Consequently a self-converse word consists of an arbitrary left half, its determined right half, and an optional strongly connected self-converse center. If \(C(x)\) counts the nonempty centered classes then
\[
 B(x)=1-A(x)^{-1},\qquad C(x)=S(x)/A(x^2)-1.
\]
Together the formulas recover the ordinary, self-converse, strong and strong self-converse counts from the same signed spectrum. They require no choices of representatives or restrictions on vertex score.

## Sharp stabilization and a connected-core recursion

A graph is even exactly when each connected component is even. One direction restricts an automorphism to a component. For the other, orient isomorphic components by the same reference orientation under chosen identifications; swapping such components adds no sign, leaving only internal automorphisms. Accordingly if \(c_{v,k}\) counts connected even graph classes with v vertices and k edges,
\[
 \sum_{n,k\ge0}e_{n,k}u^nz^k
   =\prod_{v\ge1,k\ge0}(1-u^vz^k)^{-c_{v,k}} .
\]
Thus the two-variable Euler transform is invertible, with the isolated-vertex factor \(1/(1-u)\) separated from the component recursion. Its connected counts are for **graphs**, not strongly connected tournaments.

An even graph has no component that is a single edge, since its endpoints can be interchanged independently. Each nontrivial component with k_i≥2 edges has at most k_i+1≤3k_i/2 vertices. After removing isolates a k-edge even graph therefore has at most \(\lfloor3k/2\rfloor\) vertices. Adding isolates shows that \(e_{n,k}\) has stabilized by that n. For even k≥2 the threshold is attained by a disjoint union of two-edge paths; for odd k≥3 use one three-edge star and the remaining two-edge paths. So the threshold is sharp in every nontrivial degree. The stable values for k=0,…,8 begin \(1,0,1,1,5,6,27,52,200\).

Replay: node replay.js checks A000568 through n=10, compares graph classes and weighted flip and converse traces with independent exact enumeration through n=5, and checks sharp stabilization through k=8. The computation of \(E_n\) itself uses only integer partitions and exact polynomial arithmetic. This does not recover the full isomorphism-type metagraph from eigenvalues, or resolve the distribution of Hamiltonian heights.

The [degree-57 Moore application](../moore_even_odd_pentagon_20261202/README.md) classifies the ten-vertex supports coming from pairs of disjoint pentagons and counts how often a nonzero invariant Fourier line would occur at each pentagon. Two graphs with thirteen edges give opposite orientation characters.
