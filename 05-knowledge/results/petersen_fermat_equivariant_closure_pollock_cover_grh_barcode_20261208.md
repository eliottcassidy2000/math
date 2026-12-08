# Why Petersen closes at five, what the antipodal Pollock carry loses, and where the GRH lower area lives

This integrates the [Berggren/Fermat overlap](platonic_fermat_berggren_overlap_20261206/README.md), the [27-word ternary microcosm](berggren_27_catalan_petersen_closure_20261208/README.md), the [Platonic three-to-five duality](three_to_five_duality_berggren_platonic_petersen_faces_20261208.md), the [Petersen/prime-cycle surfaces](prime_cycle_surfaces_20261207/README.md), the [rooted Pollock Euler term](prime_cycle_surfaces_20261207/SHELLS.md), the [overdue strip price](tensor_late_weight_square_mesh_golden_queue_20261208.md), and the [quartic pair taper](polygonal_pascal_two_level_pairs_quartic_prime_sign_20261208.md). The GRH statement concerns the fixed golden Hecke factor used in those notes. There is no deduction from the Moore or Pollock conjectures to GRH.

## 1. An exact simultaneous obstruction at every later Fermat-sized projective line

The two axes count different things. In degree two, every odd cycle is Moore for its own diameter, but only \(C_5\) has diameter two. In degree \(d\), the rooted local simplex has \(d\) branch vertices and dimension \(d-1\); the diameter-two collision-free graph would have \(1+d+d(d-1)=d^2+1\) vertices. The known permitted degrees are \(2,3,7,57\), with 57 undecided; see [Hoffman–Singleton](https://doi.org/10.1147/rd.45.0497). In the other direction the Berggren \(C\)-ray \((m,n)=(2+2k,1)\) reaches the primitive triangle
\[
(F_j-2,\ 2\sqrt{F_j-1},\ F_j),\qquad F_j=2^{2^j}+1,\quad j\ge1 .
\]
It does so even when \(F_j\) is composite. This is a marked hypotenuse selection a level above the original odd leg 3; it is not a primality test.

**New obstruction.** Over an even field \(\mathbf F_q\), take the \(q+1\) projective points as labels and their unordered pairs as graph vertices. The only nontrivial simple \(\operatorname{PGL}_2(q)\)-invariant diameter-two Moore graph on that particular pair space is \(q=4\), the Petersen graph. In particular no invariant deletion or reallocation of orbit types repairs this construction for the projective line of size \(17,257,65537\) or any later Fermat number.

To prove it, fix the pair \(\{0,\infty\}\). Its stabilizer acts on the other points by multiplication and inversion. A pair meeting it in one point gives one orbit of size \(2(q-1)\). A disjoint pair is \(\{x,\lambda x\}\) with a nontrivial ratio modulo inversion, and its orbit has size \(q-1\): multiplication fixes no such unordered pair nontrivially since the multiplicative group in characteristic two has no element of order two. Thus the least positive degree in any invariant graph is at least \(q-1\). For \(q>4\),
\[
 (q-1)^2+1-\binom{q+1}{2}=(q-1)(q-4)/2>0,
\]
so the Moore budget already exceeds the number of pair-vertices. For \(q=4\) it balances, and the single disjointness orbit is \(KG(5,2)\), Petersen. For \(q=2\) the pair space has size three, too small for diameter two in this setup. The symmetry constraint is essential: this does not address arbitrary graphs on those vertex sets or force Fermat primality. Indeed the proof applies even to \(q+1=F_5\), composite.

The axes meet at five for a precise reason: the degree is computed from the admissible disjoint pair sector, not the number of tree children. In \(KG(5,2)\) every pair has three disjoint neighbors and every intersecting pair of distinct vertices has one common neighbor (the complement of its three-point union). This supplies diameter two and excludes squares; three pairwise vertex-disjoint duads would require six labels, so triangles are excluded. This is an integer budget closure on the same five labels on which \(SL_2(\mathbf F_4)\cong A_5\) acts. It does not identify the next Moore degree with the next constructible polygon.

## 2. A literal topological bridge to the dodecahedral Pollock count

Take the dodecahedron's antipodal quotient, whose 1-skeleton is Petersen and whose surface is \(\mathbf{RP}^2\). Triangulate antipodal pentagons compatibly, choosing fans at the two lifts of one marked root. Their stars are disjoint: the opposite roots are distance five on the original skeleton whereas a triangulation edge lies at original distance at most two. The same distance argument prevents an edge of the quotient triangulation being doubled by antipodal identification. Each root is on three pentagons, each fan contributing three triangles, so there are nine triangles through it. The spherical cover has \(V=20\) and 36 triangles; the quotient has \(V=10\) and 18 triangles. Thus the opposing triangle counts are 27 and 9 respectively.

For any rooted triangulated surface the archived antistar count is
\[
P(n)=n+(V-2)\binom n2+c\binom n3+(2-\chi)\binom{n-1}2 ,
\]
where \(c\) counts triangles avoiding the root. It follows by counting the support of the positive barycentric coordinates off the apex, with the remainder assigned to the apex; the edge coefficient is determined by Euler's formula on the punctured surface. In our pair the antipodal surface gives the concrete polynomial
\[
P_{\rm Pet}(n)=n+8\binom n2+9\binom n3+\binom{n-1}2,\qquad
P_{\rm dod}(n)-2P_{\rm Pet}(n)=n-2+9\binom n3.
\]
The first values at \(n=1,2,3\) are \(1,10,37\) for the Petersen quotient. The ordinary dodecahedral polynomial gives \(1,20,84\). The missing antistar on the quotient has the topology of a Möbius band, not a disk; the apex local homology detects this (its relative \(H_2\) is \(\mathbf Z\)). Taking the cover but deleting only one of the two lifted root stars is why simple doubling does not produce the rooted figurate count.

For the [shared three-row edit](hex_harmonic_universal_pollock_seam_20261207/README.md) the gain of each cubic polynomial is its value at 1 minus its extrapolated value at 0. Hence dodecahedral gain is one and the Petersen-quotient gain is zero. In the double-cover difference above, the entire returned unit comes from the linear boundary term \(n-2\); the extra nine cubic simplex terms contribute **zero** to this edit. This is a concrete example of topology affecting a Pollock move, not a universal bounded-summand theorem. The distinction also prevents confusing the five regular solids (integer curvature with a spherical link) with the five currently known Fermat primes (cyclotomic constructibility).

## 3. The lower-bound carrier: a parabolic bias and persistent rectangles

For the golden Hecke prime-only discrepancy \(S(t)\) of the preceding notes, keep the optimal monotone matching with the sign convention that the overdue side is \(S(t)_-\). Each split-weight parcel is an interval from deadline to completion, cut off at \(Z\). Regard these intervals as a weighted degree-zero persistence module: each parcel has a summand alive exactly on that interval. A horizontal time cut reads the dimension with multiplicities, and the area of the stacked rectangles is exactly
\[
C_-(Z)=\int_1^Z S(t)_-\,dt.
\]
Integral blocks are literal copies; rational weights can use common refinement, and real weights can be treated as the weighted interval measure. The lower-bound shape does not rely on any nonmeasurable selector. The interval is a topological carrier of the route; distance times weight remains a metric measurement, not a homotopy invariant of an unmarked graph.

Where does the \(Z^{3/2}\) come from? The deleted prime square layer is \(Q(t)=\sqrt t+o(\sqrt t)\) for this factor. In its leading term the primes \(p\equiv4\bmod 5\) carry trace four at their squares; the progression contributes \(\sqrt t/4\) before that multiplier. Other square colors have cancellation or vanish, and higher powers are lower order; see the [Euler-factor calculation](golden_prime_seams_20261203/PRIME.md). In normalized coordinates \((t/Z,\text{weight}/\sqrt Z)\) the square layer is the region under \(v=\sqrt u\), with area \(2/3\). **Actual overdue bars do not always fill that parabola pointwise**: critical-zero oscillations bend the signed profile, and the positive part clips it. The constant appears in the difference of oriented areas and in the logarithmic mean, not as a pointwise contained subregion. This distinguishes the deterministic quadratic prime layer from the curvature term in the Pollock count.

## 4. Seven Fourier sites force extra area: unconditional limsup \(>0.67685\)

Here is an improved constant and its exact certificate. Use the three [certified ordinates of the golden factor](golden_prime_seams_20261203/PRIME.md) centered at \(1.599279244488,\ 2.603471029910,\ 3.302460266267\), with error \(10^{-11}\). Their six signed ordinates are pairwise distinct and no difference of two distinct ones is an ordinate of a critical-line zero, by the same archive's rigorous interval certificate. As in the older seven-frequency Euler transport argument, no assumption of simplicity or rational independence is used.

If the claimed limsup is infinite there is nothing to show. Otherwise \(C_-(X)=O(X^{3/2})\) implies this factor's GRH by the established one-sided transport criterion. Put \(f(y)=e^{-y/2}S(e^y)\) and
\[
d\nu_\eta=\eta\,e^{-\eta y}f(y)\,dy,\qquad y\ge0.
\]
This real signed measure has total tending to \(-1\) by the real prime-only Mellin residue \(-1/2\) divided by \(s=1/2\). The limiting quadratic read \(\int|\sum c_v e^{ivy}|^2d\nu_\eta\), for frequencies \(0,\pm t_1,\pm t_2,\pm t_3\), is a weighted star: each diagonal is \(-1\), all off-diagonal entries among the six leaves vanish, and the root-to-leaf magnitudes are at least \(1/|1/2+it_i|\). These follow by evaluating the Mellin transform at the indicated differences and multiplying by \(\eta\); the prime-square correction is regular at the nonzero differences. Thus the lower bound is carried by **three signed pairs and one shared root**, not by a rank count. Its leaf support can be drawn as the three opposite pairs of an octahedron, but no octahedral symmetry of the frequencies is assumed.

Use root amplitude \(0.308\) and on each signed leaf of the three pairs respectively \(0.168,0.101,0.077\). Choose the six independent phases of the coefficients to make the root-leaf terms positive. Their absolute sum is exactly 1, so the trigonometric weight lies in \([0,1]\). With rigorous lower magnitudes \(0.59679,0.37720,0.29939\) from the ordinate intervals, its limiting quadratic read is at least
\[
-0.308^2-2(0.168^2+0.101^2+0.077^2)
+4(0.308)(0.168(0.59679)+0.101(0.37720)+0.077(0.29939))
=0.0152862904.
\]
In particular \(\liminf\nu_\eta^+\ge0.0152862904\) and
\(\liminf\nu_\eta^-\ge1.0152862904\).
If \(C_-(Z)\le M Z^{3/2}\) eventually, integration by parts yields \(\limsup\nu_\eta^-\le(3/2)M\). Let \(M\) decrease to the limsup to get the **unconditional** conclusion
\[
\limsup_{Z\to\infty}\frac{C_-(Z)}{Z^{3/2}}
 \ \ge\ \tfrac23(1.0152862904)\ >\ 0.67685.
\]
This strengthens the old \(2/3\) parabolic lower bound for the physical cost (the previous transport paper studied a differently weighted convergence endpoint). It establishes neither an unconditional upper bound nor a broad automorphic GRH result. See [the previous seven-frequency transport matrix](growing_abc_prime_repair_20261203/TRANSPORT.md) for the inherited residue method.

## 5. Under GRH: a compact phase space gives an actual everywhere-positive liminf

Under this factor's GRH use the [uniform local mean-square zero-wave approximation](prime_transport_fifth_repair_20261203/FIFTH.md):
\[
f(y)=-1-\sum_\rho \frac{m_\rho}{\rho}e^{i\Im\rho\, y}+o_{L^2_{\rm loc}}(1),
\]
where the truncations converge uniformly in mean square on translated unit intervals and the leftover error tends to zero there. The square layer gives the constant. Define the normalized oriented area profiles \(A_\pm(y)=e^{-3y/2}C_\pm(e^y)\). They are the one-sided convolutions of \(f_\pm\) with \(e^{-3u/2}\) for \(u\ge0\), taking \(f=0\) for negative arguments. Clipping is 1-Lipschitz and the kernel is exponentially integrable. Cauchy–Schwarz on unit intervals therefore places \(A_\pm\), up to an error tending to zero uniformly at infinity, in the uniform closure of the convolved positive parts of finite trigonometric sums.

Equivalently each profile is a continuous function \(a_\pm\) on the compact closure \(K\) of the zero-phase orbit \(y\mapsto(e^{it y})_t\). Its Haar mean is \(2/3\) times the mean of \(f_\pm\). By the preceding star test both are positive; their negative-minus-positive difference is exactly \(2/3\). Neither needs independent frequencies. In fact **each \(a_\pm\) has strictly positive minimum**. For real \(y\) and \(u\ge0\), \(A_\pm(y+u)\ge e^{-3u/2}A_\pm(y)\) by monotonicity of cumulative cost. This inequality passes to all phases by continuity and density of the forward orbit. If \(a_\pm\) vanished at a phase, the inequality would force vanishing along its whole backward orbit, dense in \(K\), contradicting its positive mean. Compactness now supplies the positive minimum. In particular under GRH both oriented costs are of order \(Z^{3/2}\) at **all** sufficiently large horizons, not just selected peaks. This conclusion concerns the optimal order-preserving weighted transport; extra restrictions on the allowed matchings can only increase the corresponding minimum.

The common research lesson across the axes is to retain an actual boundary or a marked overlap: the disjoint-duad orbit closes only at \(q=4\); the antipodal cover removes an Euler correction; in the prime problem the negative DC sector fixes a mean area and six marked phase endpoints force an excess. Neither Euler characteristic nor triangle count by itself evaluates the prime residues.
