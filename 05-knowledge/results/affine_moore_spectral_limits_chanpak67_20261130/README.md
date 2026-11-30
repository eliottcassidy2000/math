# Where the odd-modulus affine spectrum helps, and where it cannot read a tournament count

2026-11-30. **PROVED:** same-board completion criterion and uniqueness of the two labelled affine completions, a shifted-spectral exclusion for large embedded affine panels, and explicit equal-spectrum prime/seven-lane tournament witnesses. **FINITE-EXACT plus an all-order reduction:** no cospectral one-arc flip across 65/67 or 67/69. Every assertion about a candidate degree-57 graph is conditional; neither major problem is resolved.

## 1. Degree 67 is not degree 57, and modulus 67 is something else

A diameter-two Moore graph of degree \(d\) is a simple regular graph on \(N=d^2+1\) vertices with
\[
 A^2+A-(d-1)I=J.
\]
Here distance two is essential. On the centered subspace the eigenvalues come from \(t^2+t-(d-1)=0\). For literal degree 67 the discriminant is 265, which is not a square. The conjugate irrational roots would have equal multiplicities in the integral characteristic polynomial, impossible in the centered dimension \(67^2=4489\), which is odd. Thus degree 67 was already excluded by [Hoffman–Singleton's classification](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf); the remaining possible degree is 57, with centered eigenvalues 7 and \(-8\).

On the other hand the multiplication incidence graph of **modulus 67** is a real Ramanujan graph, since 67 is prime. It has \(2\cdot67^2=8978\) vertices, not 4490. Its nontrivial largest absolute adjacency eigenvalue is \(\sqrt{67}\), not an eigenvalue of any putative degree-67 Moore graph. The matching numeral does not transfer the radius-two identity.

## 2. A rigidity theorem for completing an entire crossing spectrum

Inherit the [odd-modulus affine spectrum](../ramanujan_collatz_eighth_wedge_20261130/README.md). Let \(B\) be the \(q^2\)-by-\(q^2\) incidence matrix of \(y=ax+b\) over \(\mathbb Z/q\mathbb Z\), with \(q\ge3\) odd. Ask for a Moore graph on this **same vertex set** by keeping exactly these cross edges and adding arbitrary internal edges on each side. In fact the obstruction applies to **any** \(q\)-regular simple bipartite crossing graph with the same full spectrum, not just the literal affine coordinates.

A \(q\)-regular simple bipartite graph with \(q^2\) vertices per shore has
\[
 \operatorname{tr}\big((BB^\top)^2\big)\ \ge\ q^2(2q^2-q),
\]
where the expression means the trace of the squared Gram matrix. Its diagonal entries are \(q\), and the sum of the off-diagonal entries is \(q^2q(q-1)\). Each off-diagonal entry is a nonnegative integer, so squaring increases this sum unless all are 0 or 1. Equality is exactly the absence of four-cycles in the crossing graph. For literal composite \(q\), take the two points \((0,0),(q/r,0)\) where \(r\) is a proper prime divisor: they share at least two lines. Hence the fourth moment already rules out every cospectral crossing in a Moore graph, including the Ramanujan ring example at 9.

For a prime \(q\), equality holds by the prime field calculation. More generally suppose a crossing has the **field-type spectrum** with nonzero Gram eigenvalues \(q^2\) once and \(q\) with multiplicity \(q(q-1)\), and zero of multiplicity \(q-1\) (so this also covers affine incidence over any prime-power field). The preceding fourth-moment argument ensures no crossings form a square. On either shore define
\[
 D=qI+J-BB^\top
\]
(using \(B^\top B\) on the other shore). Then \(D\) is a symmetric \(0/1\) matrix with diagonal 1. Its spectrum gives \(D^2=qD\) and \(D\mathbf{1}=q\mathbf{1}\). If \(D_{ij}=1\), the corresponding rows, each of norm \(\sqrt q\), have inner product \(q\), so coincide. Thus \(D\) is a union of all-ones blocks of size \(q\), found without knowing any affine labels. These are the intrinsic parallel classes: distinct points in different blocks share exactly one cross neighbor, while those in the same block share none.

In a Moore completion an internal edge cannot join distinct parallel classes, because its endpoints would already share a cross neighbor. Every internal \(q\)-site class must be \(r\)-regular with \(r=d-q\), and its own adjacency plus length-two paths must provide exactly one route to every other vertex of the class, since no cross neighbor does. Therefore \(q=r^2+1\). The full order then gives \(2q^2=(q+r)^2+1\), or \(q=2r+1\). Combining yields \(r=2,\ q=5,\ d=7\) (excluding trivial \(q=1\)). **Hoffman–Singleton is the only possible Moore completion of this entire spectral family.** This is an all-same-board theorem, not a ban on arbitrary embeddings with a partly affine crossing.

**Exactly two labelled completions for the literal \(q=5\) coordinates.** Every degree-2 internal class must be a pentagon. Let \(E_x,F_a\) be the pentagon edge sets on the ordered height and intercept coordinates within column \(x\) and slope \(a\). The cross match \(b=y-ax\) transports \(E_x\) to the complement of \(F_a\): otherwise two transported internal edges would give a square, and both have five edges. Taking \(a=0\) forces all \(E_x\) to be the same \(E\); taking \(x=0\) forces every \(F_a\) to be its complement. Varying \(ax\) then forces \(E\) to be translation-invariant, so it has exactly the step set \(\pm1\) or \(\pm2\). Both work. Across any matched pair of classes, the direct cross contact and the two via each internal pentagon give all five endpoints once, and within each shore the intrinsic classes already split the cross two-step routes correctly. These are the two presentations of the [known affine Hoffman–Singleton construction](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v11i1r77/pdf/), exchanged by scaling both height and intercept by 2.

## 3. No degree-57 affine subpanel of order nine or larger, even without an equitable split

A sharper test is the centered **shifted** spectrum, rather than the usual absolute adjacency bound. Put \(R=\sqrt{4d-3}/2\); on the centered subspace \(A+\frac12 I\) has eigenvalues \(\pm R\). If \(X,Y\) are disjoint sets of size \(u\), their centered indicators have squared norms \(u(1-u/N)\) and inner product \(-u^2/N\). Thus
\[
 e(X,Y)\ \le\ (d+\tfrac12)\frac{u^2}{N}+ R u(1-u/N).
\]
Indeed split the indicator product into the constant and centered terms, insert \(\tfrac12 I\) in the latter, and apply the spectral norm bound. If these sets contain a \(q\)-regular bipartite incidence subgraph with \(u=q^2\), then \(e(X,Y)\ge q^3\). For degree 57 this requires
\[
 q\le \frac{15}{2}+\frac{q^2}{65},\qquad 2q^2\le3250.
\]
It fails for **every integer \(9\le q\le40\)**: the difference is concave and positive at 9 and 40. No equitable split, automorphism, or assumption on internal edges was used. This excludes even the field version of order 9, where the ring's four-cycle argument does not apply. For Hoffman–Singleton the same shifted inequality is sharp on its \(5\times5\) affine panels: \(5=5/2+25/10\). The successful smaller panel thus saturates the very inequality that prevents enlarging it to \(9\times9\) or \(25\times25\) inside the degree-57 graph. This scopes the previous [125-label orbit-chart work](../moore_125_affine_panels_and_nemenyi_inverse_20261127/README.md): a quotient panel is not a full literal panel. The conditional exclusion still allows smaller panels and nonuniform gluing.

## 4. Chan–Pak: prime and seven-lane counts in the same spectrum

The old [two-history decoder](../two_history_tournament_abc_fixed_point_20261130/README.md) explains why vertex-supported coefficients, not their uniform collapse, read ordinary path counts. Here is a control at the user's integer 67. In outgoing bitmask rows on seven vertices:
| H | Rows |
|---:|---|
| 67 | \((26,108,121,112,98,65,1)\) |
| 73 | \((26,108,121,112,66,81,1)\) |
| 79 | \((90,44,121,112,98,65,2)\) |
| 91 | \((58,76,121,112,98,66,1)\) |

All four share the exact ordinary adjacency characteristic polynomial, written reciprocally as
\[
 \det(I-tA)=1-9t^3-13t^4-17t^5-10t^6-2t^7.
\]
The 67 and 73 rows differ by one physical arc, \(\{4,5\}\). The 91 row is literally \(7\cdot13\). Thus the scalar adjacency characteristic polynomial cannot even distinguish the prime and seven-times-prime lanes in the [Chan–Pak](https://arxiv.org/abs/2308.10214) atom program. It is the same polynomial modulo **every** odd modulus too; neither characteristic residues nor longer traces repair that loss. This statement concerns characteristic polynomials, not all similarity invariants of the matrices over finite rings. Ordered joins of \(k\) such blocks multiply path counts and characteristic polynomials. Since the four counts have disjoint prime support, this gives at least \(\binom{k+3}{3}\) distinct exact heights at the same characteristic polynomial. These witness actual numbers; they do not fill the general spectrum.

**Exact local boundary.** A one-arc cospectral flip between 65 and 67 or between 67 and 69 never occurs. A count-67 tournament has a single nontrivial strong component by prime count and strong-component multiplication. [Busch's strong floor](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) bounds that component at eight vertices since the minimum at nine is 75 and the floor increases. A flip between distinct components cannot change \(H\) while preserving the characteristic polynomial: the old cross arc lies in no directed cycle; if the reversed arc creates any cycle, the shortest new cycle length changes its determinant coefficient with uniform negative sign, since no smaller new cycle or cycle pack involving it can cancel. If it creates none, the strong components are unchanged. Thus a candidate flip must occur inside the unique strong core. The exact path-chart census through eight verifies all possible core flips: at orders seven and eight there are 6 and 12 height-67 classes (including padding), respectively 5 and 10 unit-step incidences to 65 or 69, and zero cospectral ones. This is a bounded-template obstruction made all-order by the core argument, not a barrier to ordinary \(+2\) reversals.

The practical distinction for continuing the two projects: in the Moore problem the full crossing spectrum can force genuine **parallel classes and density limits**. In Chan–Pak even exact cospectrality across every modulus loses the path supports, so keep the rooted cuts, odd-cycle packs, or complete path-cover registers that an actual move uses.

### Replay

Run python3 replay.py for literal witnesses and the small spectrum/cutoff checks. Run python3 replay.py 8 for the complete order-eight unit-neighbor census. All computations use exact integers or rational arithmetic.
