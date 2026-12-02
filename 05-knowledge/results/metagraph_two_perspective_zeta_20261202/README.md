# Powers of the metagraph with the arrival perspective retained

A tiling of a tournament is a Hamiltonian-path perspective modulo its automorphisms. Here the spine diagonal is pinned, as in the [shifted-board note](../hamiltonian_spine_matrix_diagonal_20261202/README.md). The diagonal of a **transfer matrix power** is a different diagonal: it asks whether a sequence ends at the same perspective at which it began, rather than whether the individual spine arcs point forward.

Write \(C(t)\) for the class of a tiling, \(\phi\) for tile complement, and \(\tau\) for axis reflection. If we flip repeatedly with no changes of viewpoint, every two flips are the identity. If we freely choose another tiling whenever a class repeats, ordinary powers of the class adjacency count class walks, but also allow immediate return by exactly the same physical line. There is a third, exact operation between these extremes.

## The two-perspective transfer

Let \(t\) record the arrival perspective in the current class. To move again, choose another perspective \(s\) of that same class with \(s\ne t\), then flip to \(\phi s\). Removing \(s=t\) forbids reversing the exact line just traversed; it does not forbid using a *different* parallel line to the same class. That is the nonbacktracking walk of the original multigraph, with tilings as its directed half-edges. A loop at a class is two distinct half-edges, not permission to stay at a single tiling.

Define the rectangular incidence matrix \(L_{t,v}=\mathbf1_{C(t)=v}\). With \(F\) the permutation matrix for \(\phi\), the one-step matrix of this operation is
\[
K=(LL^{\mathsf T}-I)F,\qquad A=L^{\mathsf T}FL,\qquad D=L^{\mathsf T}L .
\]
Thus \(A\) is the class-level adjacency with a loop counted twice; \(D\) is the diagonal of class fibre sizes. An entry of \(K^m\) counts precisely the writable histories from one arrival perspective to another, not just which classes are joined. Its ordinary trace counts closed, nonbacktracking cyclic histories. The twisted trace \(\operatorname{tr}(\tau K^m)\) instead lets the final perspective be the axis-reflected one. It tests the exact lift, not just a return to the same merged class.

## The two determinant factors and where the diagonal enters

Use the [Ihara–Bass determinant construction](https://www.sciencedirect.com/science/article/pii/S000187089690050X) separately on the even and odd eigenspaces of \(\tau\). Since \(\tau\) commutes with \(F\) and intertwines \(L\) with converse on classes, all the operators restrict to these eigenspaces. Write \(e_{\rm blue}\) and \(e_{\rm black}\) for the numbers of original lines of each color. If \(k_+,k_-\) are the numbers of merged classes and of distinct-converse pairs respectively, put
\[
e_+=e_{\rm blue}+e_{\rm black}/2,\qquad e_-=e_{\rm black}/2.
\]
For \(n\ge3\), in a blue line both darts are fixed by \(\tau\), and black lines come in free pairs because \(\tau t=\phi t\) is impossible. Thus on each sign's dart space \(F\) has \(e_\pm\) eigenvalues of each of its two signs. Consequently
\[
\det(I-uK_\pm)
  =(1-u^2)^{e_\pm-k_\pm}
    \det\!\left(I-uA_\pm+u^2(D_\pm-I)\right).
\]
To see the factorization, write \(I-uK=I+uF-uLL^{\mathsf T}F\), invert \(I+uF\) as \((I-uF)/(1-u^2)\), and move the remaining determinant to class space by Sylvester's identity. The derivation holds separately on each space; negative exponents, if present, cancel against the displayed determinant.

This is an exact way to keep the diagonal information while computing perspective-return series on class space. In the odd factor, the off-diagonal entry between paired classes is the stay-minus-switch weight from the [signed bundle note](../metagraph_black_line_bundles_20261201/README.md). But the \(u^2\) term is not made from that difference. It uses the true number of available perspectives minus the one that would undo the incoming line. A balanced pair can cancel in \(A_-\) without removing its contribution to \(D_-\). Self-converse classes do not supply an odd vector, yet exits to them still contribute to the degree at the paired source. This factorization gives the series of aggregate signed returns, not a deterministic next state from a class alone.

## Two exact controls

**Four vertices.** The support is the five-tiling class joined to three leaves, with one loop at the five-tiling class. Each leaf has no legal way to continue after arrival, so the only cyclic histories are the two directions around the loop. The ordinary and twisted traces are both 2 for every \(m\ge1\), and \(\det(I-uK)=(1-u)^2\). In particular the loop belongs to the even factor, not to a self-map of a fine tiling under \(\phi\).

**Seven vertices.** The earlier balanced \(4+4\) bundle between distinct paired nodes represented by masks 921 and 1340 already distinguishes ordinary from twisted returns. Restrict the walks to this one bundle. For a general split \((a,b)\), starting on any one of the four sheets, a two-step ordinary return has \(a(a-1)+b(b-1)\) options: the two edges have the same sign and are distinct. A twisted return has \(2ab\) options, because the two signs are opposite; neither direct nor axis-twisted immediate reversal can then occur. Summing the four starting sheets gives
\[
\operatorname{tr}K^2=4\{a(a-1)+b(b-1)\},\qquad
\operatorname{tr}(\tau K^2)=8ab .
\]
The restricted odd trace is half their difference, \(2((a-b)^2-a-b)\). For the actual \(4+4\) bundle these figures are \(96,128,-16\). The bundle is **literally zero in the one-step odd adjacency**, yet the no-backtrack two-perspective diagonal detects it. The replay verifies these values directly on the darts, without the determinant identity.

This zeta counts prime loops of **changes of perspectives and flips**, unlike the directed zeta on vertices of a single tournament. It proposes a test for the information erased by a metagraph quotient, not a claim that these loops determine the Hamiltonian count or settle Chan–Pak.
