# A forced missing point at 3249 and a tournament Hessian that forgets four paths

Extends [the sharp two-angle upper bound](MOORE57-TWO-COMPLETIONS-AND-SPHERICAL-BOUND.md), [the +400 coclique geometry](../moore_midpoint_20261125/MIDPOINT-MOORE-PARITY.md), [the pointed-spread model](../moore57_nonlinear_tournament_pencils_20261124/pointed-spreads.md), and [path-indexed second moments](../spanning_switch_second_moment_geometry_20261205/README.md). Exact statements below, without assuming existence of the Moore graph.

## 1. A 57-neighbor shell is an exact conservation law

Let \(v_i\) be \(N\) unit vectors in \(\mathbb R^{1520}\) at the two allowed inner products \(-8/57=-64/456\) and \(1/456\). Let \(A\) record the negative pairs and \(S=(455I+J-65A)\) be the Gram matrix scaled by 456. At a center with \(k\) neighbors, project all those neighbors orthogonally off the center. The scaled Gram of the projected vectors, divided by 65, is
\[
7I-A_{N(i)}-\frac7{57}J.
\]
Indeed the Schur subtraction is \(4096J/456\). Testing this positive semidefinite matrix on the all-ones vector gives \(2 e(N(i))\le7k(57-k)/57\). Hence **every vertex has degree at most 57**, even without the hypothesis on ambient dimension.

When \(k=57\), its neighborhood has no internal edges and its projected vectors sum to zero. In the original frame this is
\[
8v_i+\sum_{j\sim i}v_j=0.
\]
Pairing with any nonneighbor of \(i\) gives exactly one common neighbor since the sum of 57 contacts with \(v_\ell\) equals \((57-65c)/456=-8/456\), so \(c=1\). Thus every degree-57 vertex sees the entire existing graph in two steps, with no ambiguities about its routes. Such a vertex will be called full.

Set \(s=3250-N\), \(\delta_i=57-k_i\), and \(C=56I+J-A-A^2\). Then \(C_{ii}=\delta_i\); off the diagonal \(C_{ij}\le1\) is the exact defect in the short-route count. The full rows and columns of \(C\) are zero. Counting distinct second neighbors through a full vertex gives \(\sum_{j\sim i}\delta_j=s\). The commutator supplies a second marked constraint:
\[
AC-CA=AJ-JA,\qquad (AC)_{ij}=\delta_j\quad (i\ {\rm full}).
\]
This follows because the powers of \(A\) commute with \(A\). This marks which defect row a full neighbor can see, rather than just summing defect counts over all vertices.

The global frame-potential calculation from the previous note, with average degree \(D\), gives
\[
\frac N{1520}\le1+\frac{N-1+4095D}{456^2},\qquad
D\ge57-\frac{97}{2925}s .
\]
A full vertex therefore exists whenever \(s\le30\) (positive \(N\)). For \(s\le29\) there are more than 57 full vertices by the same degree-sum bound; taking a full nonneighbor of any deficient \(j\) and using the commutator shows \(\delta_j\le s\): its full neighbor block in the multiplication has size at most \(s\), and the diagonal entry \(C_{jj}\) is not in that block.

## 2. At 3249 the missing point is forced, in the same sphere

Take \(s=1\), so there is at least one full vertex. Every full vertex has exactly one deficient neighbor \(x\), and that \(x\) has degree 56. The commutator says \(C_{xj}=\delta_j\) for every \(j\). For \(j\ne x\) the left side is at most 1, so **all deficient vertices have degree 56**. Moreover, if a deficient \(x\) touches any full vertex, it has \(C_{xj}=1\) for every *other* deficient \(j\): it is neither adjacent to it nor shares a neighbor with it. Thus \(x\) has only full neighbors. There cannot be an isolated-from-full deficient vertex \(y\). Such a vertex cannot touch any active deficient \(x\) by this same equation, and could not be reached in two steps from a full vertex, contradicting the full-vertex rule. So every deficient vertex is active and all deficient pairs have distance at least three.

If \(b\) vertices are deficient, counting full–deficient edges in both directions gives \(3249-b=56b\), hence \(b=57\). Add one vertex adjacent to just those 57 vertices. Two deficient old vertices now have exactly one common neighbor, the new vertex. Every old pair touching a full vertex already had the required short-route count and cannot gain a route through the new vertex, because the full vertices do not meet it. The new vertex is adjacent to no two vertices joined by an edge or a two-step route, and each full old vertex has exactly one neighbor among its 57 neighbors. This is the degree-57 Moore graph.

The completion is geometric and unique too. Let \(w=-\sum_i v_i\); the old Gram row sum is \(65\delta_i-1\) in units of \(1/456\). Thus \(\|w\|^2=(65\cdot57-3249)/456=1\), and its inner products are \(-64/456\) on precisely the deficient vertices and \(1/456\) elsewhere. The old span is all of \(\mathbb R^{1520}\): repeating the old trace bound at rank 1519 caps \(N\) at \(\lfloor236600\cdot1519/(456^2-64\cdot1519)\rfloor=3245\). Any sphere completion therefore has this same point.

**Dichotomy:** either the maximum is 3250 or it is at most 3248. Any proof excluding 3250 immediately excludes 3249, and any construction of 3249 settles existence affirmatively. The result does not decide which case holds.

For \(s=2\), the explicit new subproblem is already binary: a full vertex's block is a single defect-2 vertex or two defect-1 vertices. The latter rows of \(C\) add to the deficit vector. On active defect-1 vertices, the graph of these two-element blocks has no repeated edges (two common full neighbors would violate their \(C_{xy}=0\)); on these rows the entries are binary, because row pairs sum to 1 and entries are integers at most 1. Adjacent rows are complementary, which forbids an odd cycle. This gives a bipartite relative-color problem on the active rows. Global alignment of components and vertices with no full neighbor are not covered by the 3249 proof.

## 3. Exactly where the +400 pattern enters

It is not forced that a Moore graph has a 400-coclique. If it has one, the Hoffman bound is tight: the eigenvalues are \(57,7,-8\), and equality on \(1_I-|I|\mathbf1/3250\) gives \(A1_I=8(\mathbf1-1_I)\). Outside vertices are the blocks of a Steiner \(2-(400,8,1)\) design. This gives two different ways a missing point reads in the 3249 experiment:

- If the 400 coclique sites are still present, the unique added vertex touches precisely eight of them. They are precisely the eight deficit sites in the coclique. The 28 pairs among these eight sites are the only pairs missing their unique outside block.
- If an old 400-coclique lost one of its own sites, its 399 surviving sites retain 57 blocks of size seven. Those 57 blocks partition the 399 sites (each surviving point had a unique block with the missing point), and all other blocks still have size eight. This is a literal \(56/57\) restoration, not evidence that the coclique is compulsory.

The numerical \(2^{3075}\) from [the scaffold count](MOORE57-TWO-COMPLETIONS-AND-SPHERICAL-BOUND.md) counts coordinate labels with a fixed 2-divisibility, whereas \(\mathbb R^{1520}\) counts linear directions in one Gram factorization. Neither is a proxy for the other. An elementary non-Moore lower comparison: 217 disjoint copies of \(K_8\) give \(1736\) vectors in the same dimension. Here \(7I-A\) is positive semidefinite with rank \(7\cdot217\), and \(J\) adds one to the rank. This is sharp within graphs of spectral radius at most 7: each component contributing to its nullity has spectral radius 7 and at least eight vertices, and \(J\) reduces the nullity by one if any such component exists.

## 4. What second derivatives of a tournament do and do not see

Let \(a_{ij}\) be the skew signs of a tournament, and \(g_i=\pm1\) a cut gauge. Soften every Hamiltonian path test by one parameter \(t\),
\[
Z_g(t)=\sum_{P}\prod_{(i,j)\in P}\frac{1+t\,a_{ij}g_ig_j}{2},
\]
with all ordered spanning paths summed. \(Z_g(1)\) is the full path count for that cut gauge. Reversal makes the odd powers vanish. For the second coefficient, two disjoint selected edges cancel by reversing one run; adjacent selected edges form an oriented triple with sign \(a_{ik}a_{kj}g_i g_j\). Collapsing that block leaves \((n-2)!\) orderings. Hence the whole quadratic response has the exact form
\[
[t^2]Z_g(t)=\frac{2(n-2)!}{2^{n-1}}\sum_{i<j}(A_{\rm skew}^2)_{ij}\,g_i g_j .
\]

Even **this entire map on all gauges** does not recover the height. On vertices 0 through 5, orient ascending by default and reverse
\[
\{01,03,05,13\}\quad\text{or}\quad\{02,04,05,12,14\}.
\]
The skew squares are identical. The second-order terms also agree if Fourier degree is measured in the gauge at \(t=1\), rather than in the softening parameter. The exact difference is
\[
Z^{(1)}_g(t)-Z^{(2)}_g(t)=t^4 g_3g_5(g_0+g_1)(g_2+g_4).
\]
At \(g=\mathbf1\) the counts are 17 and 13. To replay, loop through all 720 permutations and the 32 subsets of their five edges; add the product of the selected arrows in the bin indexed by number of selected edges and XOR of their endpoint masks; divide by 32. The difference bins are exponent 4 and masks 45,46,57,58, each with coefficient 1. A separate visited-set recurrence, extending a directed path to unused outneighbors, gives 17 and 13 at \(t=1\). This is a pair whose first missing information is a four-label correlation coming from two disjoint length-two runs.

The previous [path-indexed second-order probe](../spanning_switch_second_moment_geometry_20261205/README.md) does succeed for a different reason: keep two path labels and use a correcting cut shift, so their joint indicator reads a single relative arrow, rather than summing over all paths first. Once a gauge is specified it reconstructs the marked board. Existence and oddness of a spanning path count are structural for tournaments, by [Rédei's theorem and its cycle expansion](https://arxiv.org/abs/2307.05569), not the consequence of a universal scalar Hessian. The common strategy with the spherical proof is to **keep the second-order defect attached to named rows**; the computation above shows exactly what averaging can destroy.
