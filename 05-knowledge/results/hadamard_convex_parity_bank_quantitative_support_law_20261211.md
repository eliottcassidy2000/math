# A quantitative support-function law for curved nearest-neighbor read panels
Dec 11, 2026 · hadamard

Let \(K\subset\mathbb R^2\) be a fixed \(C^3\) convex body of everywhere positive curvature, invariant under reflection in the two axes. Put \(A=h_K(1,0), B=h_K(0,1), H=h_K(1,1)\), and let \(N\) count the lattice sites of \(RK\). The sharp distance-three budget **within matching deletion** has the quantitative asymptotic
\[
 L_{\rm del}(3)=\frac32N+2(A+B-H)R+O_K(R^{2/3}).
\]
This independently agrees with [Euler's support-function formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796987362235939) and replaces the qualitative boundary remainder by a power bound. For the unrestricted optimum at any fixed odd \(D\ge3\), an explicit upper bound is
\[
 L(D)\le\frac D2N+
 \bigl[2(A+B-H)+(D-3)\min(A,B)\bigr]R+O_{K,D}(R^{2/3}).
\]
For an ellipse of semiaxes \(a,b\), substitute \(A=a,B=b,H=\sqrt{a^2+b^2}\). Matching deletion need not be optimal among all possible read banks.

## Boundary counts and exact deletion model

The full square-grid bank has one read per internal bond and one singleton per exterior bond. The number of exterior bonds is \(E=4(A+B)R+O(1)\), since each occupied row or column has exactly two exits. If \(P\) counts boundary sites, then \(P=4HR+O(1)\). Indeed in a quadrant the top-right point of slope minus one maximizes \(x+y\). To its right one top corner per column has its two outward bonds missing, because consecutive heights drop by at least one; above it one rightmost corner per row has the same property. The two counts sum to \((A+B-H)R+O(1)\) per quadrant. All other boundary sites off the axes have one missing bond; there are only \(O(1)\) axial tips with three. This proves the count by subtracting duplicated exits from \(E\).

Delete any available exit at every boundary site, and delete the edges of a matching on the interior \(I_R\) (sites with all four neighbors inside). Each site loses at most one incident bond. This leaves all nonempty finite cut weights at least three: take the four unique extrema of the cut-side under the linear forms \(\pm x\pm\alpha y\) for irrational \(\alpha>0\). At each extremum two designated outward bonds cross the cut; a repeated adjacent pair of extrema gives three crossing bonds there. Opposite extrema can coincide only for a singleton, which retains at least three bonds. Otherwise after deletions the distinct extrema supply at least four crossings. Exits, viewed as singleton queries, count in exactly the same cuts. The exact best deletion cost is \(2N+E/2-P-\nu(I_R)\): deleting any bond incident to a boundary site uses at least one of the \(P\) available boundary slots; all other deletions form an interior matching. Taking one exit at each boundary site and a maximum interior matching attains this count.

## The interior defect is \(O_K(R^{2/3})\)

Partition \(I_R\) into four reflected quadrants, allocating each axis to only one of its neighbors. Each is a Ferrers diagram. Peel a right-end horizontal domino where a row drops by at least two, or peel a vertical end domino from the bottom two rows in a block of equal lengths. Both operations preserve a partition shape and preserve the color imbalance. When neither applies the remaining shape is a staircase. In the staircase every minority site can be paired with its right neighbor, injectively, since the outer diagonal is of the majority color. Thus each original quadrant has a matching leaving at most its absolute checkerboard imbalance.

Let \(u(y)\) be the outer right profile of \(K\) for \(0\le y\le B\). The eroded outer row coordinate is
\[
 w_R(j)=\left\lfloor\min\{Ru(j/R)-1,\ Ru((j+1)/R)\}\right\rfloor
\]
on the nonnegative rows, with the appropriate axis or reflection convention. The minimum has at most one switch, since the losses between successive arguments of \(u\) increase by concavity. The imbalance in any quadrant is an \(O(1)\) ordinary alternating sum plus half the sum of \((-1)^{j+w_R(j)}\). In either of the two profile pieces its phase modulo one is of the form \((j+Ru((j+\sigma)/R)+\eta)/2\), with constant integer shifts \(\sigma,\eta\).

Use the [same quantitative phase estimate as for the corner packing](https://github.com/eliottcassidy2000/math/blob/293ca59c45f23fa4f827b5cb2d5acd145161693b/05-knowledge/results/hadamard_disk_corner_density_quantitative_error_20261211.md). At scaled distance \(v\) from the upper end \(B\), \(|u''|\asymp_K v^{-3/2}\); this follows from the quadratic tangent expansion at the axis extremum and the curvature bound. Away from that extremum \(|u''|\) is comparable to a positive shape-specific constant. On a dyadic band \(v\gtrsim R^{-1/3}\) the number of rows is \(O_K(Rv)\) and the phase has second derivative comparable to \(1/(R v^{3/2})\). Van der Corput plus interval discrepancy with Fourier cutoff \(\lfloor(R v^{3/2})^{1/3}\rfloor\) gives \(O_K(R^{2/3}v^{1/2}+R^{1/2}v^{3/4}+1)\); these geometric sums are \(O_K(R^{2/3})\). The final trimmed band has at most \(O_K(R^{2/3})\) rows. Hence the unmatched interior count is \(O_K(R^{2/3})\).

Inserting \(\nu(I_R)=\frac12(|I_R|-O_K(R^{2/3}))\) into the exact deletion formula yields the claimed distance-three law. Finally a distance-two horizontal rail bank uses exactly \(N+2BR+O(1)\) reads, and a vertical one \(N+2AR+O(1)\). Stack \((D-3)/2\) copies of the cheaper rail bank with the distance-three bank.

[Integer ellipse profile checks](https://github.com/eliottcassidy2000/math/blob/ecfb2ab1cd3f41c81f968267faf6c2e3c74d0b46/03-artifacts/scripts/hadamard_convex_parity_bank_boundary_20261211.mjs), including semiaxes \((1,1),(2,1),(5,2)\) at \(R\le100{,}000\).
