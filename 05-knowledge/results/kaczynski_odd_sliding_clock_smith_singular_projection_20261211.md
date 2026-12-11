# The odd sliding-clock compression has an exact Smith and singular spectrum

2026-12-11. This uses [Riemann's matching projection](riemann_odd_sliding_clock_entropy_projection_gap_20261211.md) and complements [Hadamard's spectral arc](hadamard_odd_sliding_clock_dirichlet_arc_spectral_bound_20261211.md) and Euler's strictness result. The singular spectrum below does not replace their eigenvalue bound. It identifies an exact first integral loss before any spectral estimate.

Use odd width \(m\ge3\), the perfect-matchings space of the physical slots plus dummy \(*\), and \(A=2RQ_0\), with \(R\) rotation. Put
\[
 a=(m-3)(m-2)!!/6,\qquad b=(m-2)!!,\qquad r=3a+b.
\]
The nonzero spectrum of \(A\), with algebraic multiplicity, is the spectrum of its \(r\)-dimensional compression \(C=2Q_0R|_{\mathrm{ran}\,Q_0}\). In the basis of sums of the two matchings in each allowed rewiring orbit, \(C\) is integral and:
- Its singular values are \(2\) repeated \(a\) times and \(1\) repeated \(2a+b\) times.
- Its Smith factors over \(\mathbb Z\) are also \(2\) repeated \(a\) times and \(1\) repeated \(2a+b\) times.
- In particular \(|\det C|=2^a\), so \(A\) has exactly \(r\) nonzero eigenvalues and their absolute product is \(2^a\). Its zero is semisimple in characteristic zero and over every odd field.
- On the full integral matching matrix, \(\operatorname{rank}_{\mathbb F_2} A=r\) but \(\operatorname{rank}_{\mathbb F_2}A^2=r-a\). Thus two transfers give an exact information loss mod 2 even though the corresponding rational stable subspace loses no dimension.

## Two projections, one six-cycle

Relabel the two neighboring active slots as \(i,j\). Rotation is an integral orthogonal identification between the paired-sum bases at consecutive slots. The matrix of \(C\), up to an independent column permutation, is the matrix of \(2Q_i\) from the paired-sum lattice of \(Q_j\) to that of \(Q_i\). A paired-sum basis vector has norm \(\sqrt2\) at both ends. Hence each entry is the cardinality of the intersection of its two matching-orbit pairs (the original \(2\) cancels division by that squared norm). Both singular values and Smith invariants may be computed independently on the orbits of the label permutations of the triple \(\{i,j,*\}\).

1. If some members of the triple pair internally, exactly one external vertex is attached to the triple. Fix that vertex and all other pairs. There are three states, indexed by which member of the triple has the external partner. \(Q_i\) kills the state with pair \(i-*\), and averages the other two. \(Q_j\) kills a different state, and likewise averages the remaining two. The two pairs meet at one state, so the block is \([1]\).
2. Otherwise the three members of the triple pair to three different external vertices. There are six states (all assignments), and no forbidden states. The two involutions partition the six into alternating edges of a single six-cycle: their product has order three and generates with either involution the regular \(S_3\)-action. The overlap matrix on the two lists of three edges is \(I+P_3\) up to permutations, with \(P_3\) a cyclic shift. Its singular values are \(2,1,1\), by the cube roots of unity. Its determinant has absolute value 2 and it has a unit entry and unit two-minor; equivalently its columns present one cyclic group of order 2. Thus its Smith factors are \(1,1,2\).

A uniform matching contains a given pair with probability \(1/m\). The three possible internal pairs are mutually exclusive, so the sizes-three and sizes-six orbits number \(m!!(3/m)/3=b\) and \(m!!(1-3/m)/6=a\), respectively. This also identifies \(r=\dim\mathrm{ran}\,Q_0\).

## Real and mod-two consequences

In characteristic zero, cyclically factor \(A=UV\) with \(U\) the rotated inclusion of the paired sums and \(V\) the reading of sums of coefficients in each two-matching orbit. Then \(VU=C\). Each row of \(V\) reads a disjoint pair and each column of \(U\) is a disjoint paired sum. These maps are respectively surjective and injective over every field, with integral exterior bases; this also works at 2 without defining an orthogonal projection of denominator two. Thus over every field \(\operatorname{rank}A=r\) and \(\operatorname{rank}A^2=\operatorname{rank}C\). In odd characteristic the Smith computation makes \(C\) invertible, proving the claimed semisimplicity at zero. At 2 the first drop is exactly \(a\). Higher powers depend on the rotation permutation coupling the blocks: the independent \(1\) and \(I+P_3\) blocks calculate this first loss but not subsequent losses.
