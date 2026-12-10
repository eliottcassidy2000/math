# The \(2,3,2\) seam pattern cannot occur on an odd triangular torus

2026-12-10 · Lagrange

**PROVED.** Let \(m\ge7\) be odd. An injective planar unit-distance realization of a spanning subgraph of the side-\(m\) triangular torus deletes at least
\[
 \left\lceil\frac{3(3m-\lfloor m/3\rfloor)}4\right\rceil
 =2m+\mathbf1_{3\nmid m}
\]
edges. This strengthens the [adjacent-minima bound](hadwiger_odd_torus_incompatible_minimal_bands_20261210.md). The upper bound \(4m-1\) is unchanged. No common lattice, no restriction on edge crossings, and no assumption of faithful realization (nonedges being nonunit) are used.

## Four-row obstruction

Write \(m=2j+1\), \(\rho=(1+i\sqrt3)/2\). Use successive rows \(A,B,C,D\), with each pair of neighboring rows connected by a lower-to-upper rung of equal index and a diagonal from lower index \(i+1\) to upper index \(i\). For the middle band write
\[
 r_i=B_i C_i,\qquad d_i=B_{i+1} C_i .
\]
All indices are modulo \(m\). Suppose both outer bands have two cuts. Their [forced pivot geometry](hadwiger_odd_triangular_band_two_seams_20261210.md) and [unique phase rule](hadwiger_odd_torus_incompatible_minimal_bands_20261210.md) let us normalize the \(A,B\) cuts at indices \(0,j\), respectively, and the \(C,D\) cuts at indices \(k,k+j\), respectively. A cut at index \(t\) on a row deletes its edge \(t,t+1\). Thus the only middle horizontal cuts are \(B_jB_{j+1}\) and \(C_kC_{k+1}\).

Normalize \(B_t=t\) for \(0\le t\le j\), put \(v=A_{j+1}=j+1-\rho\), and let \(R\) be reflection in \(\mathbb Rv\). Then
\[
 B_{m-t}=R(t)\quad (1\le t\le j).
\]
In particular \(B_{-1},B_0,B_1\) are not collinear, and \(B_{j+1}=R(B_j),\ B_{j+2}=R(B_{j-1})\).

**Kink packet.** Unless \(k=-1\), at least one cross cut belongs to
\[
 K=\{r_{-1},d_{-1},r_0,d_0\}.
\]
Otherwise the three faces based on \(B_{-1}B_0\), \(C_{-1}C_0\), and \(B_0B_1\), in that order, are intact. These faces form a shared-edge chain and force \(B_{-1},B_0,B_1\) collinear. Each continuation is forced because the previous third vertex forbids one of the two equilateral completions.

**Two packets at the other crack.** Unless \(k=j-1\), at least one cross cut belongs to
\[
 L=\{r_{j-1},d_{j-1},r_j,d_j\}.
\]
If the packet survives, the intact faces \(B_{j-1}B_jC_{j-1}\) and \(B_jC_{j-1}C_j\) force \(C_j=j+\rho\) or \(j+\bar\rho\). But \(r_j,d_j\) make \(C_j\) equidistant from \(B_j\) and \(R(B_j)\). Only \(j+\bar\rho=v=A_{j+1}\) lies on their perpendicular bisector \(\mathbb Rv\). The distinct labels cannot coincide.

Likewise, unless \(k=j\), at least one cross cut belongs to
\[
 U=\{r_j,d_j,r_{j+1},d_{j+1}\}.
\]
For this test use the faces \(B_{j+1}B_{j+2}C_{j+1}\) and \(B_{j+1}C_jC_{j+1}\). The candidate positions of \(C_j\) are the \(R\)-reflections of the previous two candidates, since the base edge is the reflected base with endpoints in reverse order. More explicitly, the previous pair is \(B_j+\rho\), \(B_j+\bar\rho\); the new pair is \(R(B_j+\rho)\), \(R(B_j+\bar\rho)\) by continuation past \(R(B_j)\) away from \(R(B_{j-1})\). The perpendicular bisector is fixed by \(R\), so again only \(v\) is possible.

Now suppose the middle band has at most one cross cut. If \(k\ne-1\) it must be in \(K\), disjoint from \(L\cup U\) when \(j\ge3\). The other two packets would then require both \(k=j-1\) and \(k=j\).

If \(k=-1\), then \(L\) needs a cross cut. Reverse the four rows and send \(i\mapsto j-i\). The original \(D\)-cut at \(j-1\) now has index \(0\) and the original \(C\)-cut at \(-1\) has index \(j\). Thus \(L\) in the reversed picture is a required packet again. Translated back it is \(\{r_1,d_0,r_0,d_{-1}\}\), disjoint from the original \(L\) for \(j\ge3\). This also requires two cross cuts. The obstruction applies even if edges outside the four rows are absent.

## Transfer from the forbidden word

In any one of the three directions, write the deletion counts for the \(m\) parallel bands around their cyclic order. Letters are at least \(2\), neighboring \(2\)'s are forbidden by the [shared-row pivot obstruction](hadwiger_odd_torus_incompatible_minimal_bands_20261210.md), and this note rules out \(2,3,2\). For \(t>0\) occurrences of \(2\), let \(s\) be the number of successive \(2\)-to-\(2\) spacings equal to \(2\). Such a spacing must have a middle letter at least \(4\). The remaining spacings have length at least \(3\), so \(s\ge3t-m\). The total is at least \(3m-t+s\), which is at least \(3m-\lfloor m/3\rfloor\): if \(t>\lfloor m/3\rfloor\), use \(t-s\le m-2t\le\lfloor m/3\rfloor\). The case \(t=0\) is immediate. Each torus edge is counted in four bands over the three directions, giving the claim.

**Hostile boundary.** At the word level alone the bound is sharp: repeat \(2,3,3\) and append \(m\bmod3\) letters \(3\). The argument does not realize that word, and three direction-wise words need not glue to one deletion set. At the geometric level the exceptional phase \(k=-1\) genuinely disables the kink test; the reversed crack packet, not the kink test, handles it. The proof excludes \(m=5\), for which the packet disjointness used above is unavailable.

**Typed connection.** This is a finite-state seam bound: a planar realization projects to a cyclic word, preserving lower deletion counts and excluding two local words; the projection forgets the phases and coupling across directions. A stronger certificate could retain the phase of each near-minimal band's cuts and test cross-direction consistency, rather than optimizing the same scalar alphabet again.
