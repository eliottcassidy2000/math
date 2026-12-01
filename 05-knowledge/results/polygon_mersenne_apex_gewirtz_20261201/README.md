# Cyclotomic heights, exact apex inversion, and the rank of a Gewirtz chart

2026-12-01. **PROVED** (the final form-type test also uses a small exact finite calculation). Neither unrestricted Chan–Pak nor existence of the degree-57 Moore graph is decided.

## 1. What a very large regular polygon gives, and what it does not

For an odd number of sides, the Gauss–Wantzel criterion is exactly that the order be a squarefree product of Fermat primes. An additional Fermat prime \(P=2^{2^j}+1\) would add 32 odd polygon orders using \(P\) and any subset of the five known Fermat primes. All 32 numbers already have tournament realizations **even if the candidate \(P\) is composite**: \(2^s+1\) is realized by reversing the first-to-last arc of a transitive tournament on (s+2) vertices, and ordered joins multiply the counts. In the other direction, the [inherited three-port Mersenne clock](../../../session197/palindrome-mersenne-clocks/PROOF.md) realizes \(2^p-1\) for all \(p\ge4\) on (p+2) vertices. \(2^2-1=3\) occurs and \(2^3-1=7\) is forbidden. In particular neither a new Fermat prime nor a new Mersenne prime can, by itself, yield a new spectrum hole. The product of the first five Fermat primes is \(2^{32}-1\), so the sparse clock gives just **34 vertices** for that whole polygon order rather than the 41 vertices from joining the five wrap witnesses.

By contrast, if \(M_p=2^p-1\) is prime with \(p>2\), then the Galois group of its real cyclotomic (squared-chord) field is cyclic of odd order \(2^{p-1}-1\). It has no nontrivial quadratic substep. The real cyclotomic (squared-chord) field of the regular \(E_p\)-gon for \(E_p=2^{p-1}M_p\) lies over this field with degree \(2^{p-2}\); the extra factor is achieved by a tower of quadratic extensions, but it cannot remove the odd obstruction already downstairs. At \(p=3\) the real heptagon starts this family with a cubic; at \(p=61\) the odd degree is \(2^{60}-1\). These are field degrees, not graph degrees or tournament heights. The useful geometric lesson is to track exactly what a quadratic step can change and what it must preserve. [Wantzel](https://www.numdam.org/item/JMPA_1837_1_2__366_0/) · [Euclid IX.36](https://mathcs.clarku.edu/~djoyce/java/elements/bookIX/propIX36.html) · [GIMPS entries, including exponent 61](https://www.mersenne.org/primes/) · [Earlier Fermat/Moore comparison](../chanpak_63_group_actions_20261129/POLYGONS.md).

There is no corresponding global rotation of a degree-57 Moore graph. A prime-order automorphism of order \(P>57\) would fix a vertex because \(P\) does not divide 3,250. It then fixes each of its 57 neighbors, and the argument propagates through the connected graph. This applies to any hypothetical sixth Fermat prime. It does not restrict an encoding that uses the polygon without inheriting its rotation.

The inherited identity
\[
 (2^{p-1}-1)(2^p+1)=E_p-1
\]
for \(p\ge5\) gives a simple two-component ordinary-path witness on \(2p+3\) vertices, including 65 at exponent 31 and 125 at exponent 61. This is not the best known witness: the repository already has a **124-vertex strong lower** at 61 and a **60-vertex physical crossing** at 31. It also already has the three-contact upper \(E_p+1\) for every even \(p\ge4\). The new results below concern exact inverse and obstruction, not new credit for these targets. [Strong lower and other 125-site hosts](../chanpak_midpoint61_latin_20261125/SEAM.md) · [Actual \(E_{31}\) crossing](../chanpak_e31_physical_20261122/README.md) · [Even exponent rail and norm mod 7](../chanpak_perfect_wieferich_seams_20261122/PROOF.md).

A two-component scalar factorization never gives a unit flip from that tournament, at **any** exponent. In fact, if a tournament has two or more nonsingleton strongly connected components, no single arc flip changes its count by two in either direction. A flip within a component carries the other odd factor at least three. A flip between components creates no losses of old odd cycles, since the old arc was on none. If both endpoint components are nonsingleton, the tail of the new backward arc has an in-neighbor in its component and its head an out-neighbor in its component; these give two new triangles. If a nonsingleton component is strictly between the endpoints it gives at least three new triangles. Otherwise, unless the two endpoint components already supplied two triangles, at least one nonsingleton component is outside the interval. In that case every new cycle is confined to the interval; any new odd cycle packs with an old directed triangle outside it, contributing at least six in total. If no new odd cycle appears the count stays unchanged. This proves the assertion by the [ordinary odd-cycle packing formula](https://arxiv.org/abs/2307.05569).

## 2. A square-root exact inverse, not a residue sieve

A **one-apex word** \(w\) gives a transitive exterior ordered from left to right and an apex \(a\). A bit 0 means \(a\) beats that site; 1 means the site beats \(a\). All odd cycles use \(a\), so
\[
 H(w)=1+2C(w),\qquad
 C(w)=\sum_{i<j:\,w_i=0,w_j=1}2^{\max(0,j-i-2)} .
\]
For each indicated pair the intermediate exterior vertices form an even-size subset. Leading ones and trailing zeros can be stripped without changing the count. If a trimmed word is nonempty, it starts 0 and ends 1. For length \(n\ge3\), its end-to-end contribution gives \(2^{n-2}\le H-1\). Also \(H-1<2^n\): for any one at position \(j\ge1\) its contributions to (H-1) would sum to \(2^j\) if all earlier positions were zero.

Split a trimmed word into two blocks. Read the left block with bits complemented as ordinary binary \(U\); read the right block backwards as ordinary binary \(V\). Write (K(U)) for \(C\) on the left block of that address. Reversal and complement together preserve \(C\), so the right block gives (K(V)). For every \(U\ge0\), \(0\le K(U)\le\lfloor U/2\rfloor\): a zero with \(r\ge1\) following sites contributes at most \(2^{r-1}\), and the last position contributes zero. The exact count is
\[
 H-1=2K(U)+UV+2K(V)+[U\text{ odd}][V\text{ odd}].
\]
The single correction adds the missing unit for the adjacent crossing pair. If the left length is \(\lfloor n/2\rfloor+1\), the right length is at most one less. In particular \(V+1\le U\). Equality can occur only with \(V\) all ones in binary, so \(K(V)=0\); also \(U\) is then even for a nonempty right half. Therefore the final two terms besides (2K(U)+UV) sum to strictly less than \(U\), and
\[
 V=\left\lfloor\frac{H-1-2K(U)}{U}\right\rfloor .
\]
Test both lengths \(n=\operatorname{bitlength}(H-1),\operatorname{bitlength}(H-1)+1\), all \(U\) of the indicated left length, and the exact displayed identity. This is a complete enumeration of trimmed words in \(O(\sqrt H\log H)\) elementary arithmetic operations using the linear scan for \(K\), with exceptional \(H=1,3\) immediate. It is not a constructive inverse for all odd values: **2,432,582,681**, the smaller prime factor of \(E_{61}+1\), has no one-apex word, although it has a known 34-vertex witness with two apexes. The larger **1,092,853,292,237,112,554,142,488,617** is far outside this exhaustive run. The replay returns all four one-apex addresses of \(5,042,777,503\) from the exponent-31 factorization. [Earlier prime fibers and two-apex witness](../chanpak_fermat_solids_seams_20261122/UPPER-PRIME-PROFILES.md).

## 3. Sharp exclusion for a unit flip preserving the same apex

Suppose both tournaments become transitive after deleting the **same** apex. If its arc to a pivot is flipped, let (U,V) address the parts strictly before and strictly after the pivot as above. Now a left zero and right one are separated by the pivot, so their \(C\\)-contribution is (UV), not (UV/2). With the pivot a 1 or 0 the two extra \(C\\)-contributions are respectively \(\lceil U/2\rceil,\lceil V/2\rceil\). Up to exchanging the roles by converse, a unit flip therefore has
\[
 \lceil V/2\rceil=\lceil U/2\rceil+1,\qquad
 m=2\left(UV+K(U)+K(V)+\lceil U/2\rceil\right)+2
\]
where \(m\) is its ordinary absolute midpoint. In particular \(V\le U+3\), and the elementary \(K\) bound gives
\[
 U^2\le m/2\le U^2+\tfrac92 U+3<(U+3)^2 .
\]
This determines the answer at a prescribed midpoint in **three possible left addresses and two possible right addresses per left**, with work polynomial in the bit length. Trimmed widths do not have to be specified. An accepted pair is sufficient: put the pivot between the decoded addresses and flip its apex arc.

Put \(t=2^{p-1}\ge4\). The nearest possible such midpoints strictly below and above \(E_p=2t^2-t\) are exactly
\[
     2t^2-3t/2 = E_p-t/2,\qquad
     2t^2+3t/2 = E_p+5t/2.
\]
For the left boundary take \((U,V)=(t-2,t)\), using \(K(t-2)=t/4, K(t)=t/2\). Every \(U\le t-3\) has \(V\le t\), and \(UV+K(U)+K(V)+\lceil U/2\rceil\le t^2-3t/2-5/2\); the other choice \(U=t-2,V=t-1\) is smaller too. For the right boundary take ((t-1,t+1)), using \(K(t-1)=0, K(t+1)=t/4\). Every \(U\ge t-1\) has \(V\ge t+1\). At \(U=t-1,V\ge t+2\) the product alone increases by at least \(t-1>t/4\), and at \(U\ge t\) the product is at least (t(t+1)); the pivot contribution never decreases. This proves both extrema.

If the flipped arc instead joins two exterior sites, preserving transitivity forces them to be adjacent in the exterior order. Equal bits give no change. Treat unequal bits as the swap \(01\leftrightarrow10\). The adjacent pair contributes one extra to (C(01)). The other changes are all nonnegative: each previous zero contributes the increase from moving the one a step right, and each later one contributes the increase from moving the zero a step left. The increase \(2^{\max(0,r-1)}-2^{\max(0,r-2)}\) vanishes just for distance \(r=1\). Hence for a unit flip the trimmed word is just the pair, possibly with one preceding 0 and/or one following 1. The only midpoints are \(2,4,10\).

**Consequence:** no pair with the same transitive deletion vertex can cross \(E_p\) with half-gap one, for any \(p\ge3\), irrespective of order and whether the flip touches the apex. At 61 the nearest lower unit midpoint in this class misses by \(2^{59}\). An edge can leave the class, or both endpoints can admit different apexes; neither is excluded. This guard is complementary to the previous [exact large-gap midpoint](../chanpak_midpoint61_latin_20261125/CENTER.md) and [bounded exterior exclusion for transitive homogeneous ports](../chanpak_twelve_return_arcs_20261130/README.md).

## 4. A lower ternary rank bound for all Gewirtz routes together

This is a **conditional chart obstruction**, not a statement about automorphisms of a Moore graph. Use the inherited [Gewirtz point–line route test](../moore_fixed_order_spectra_20261124/GEWIRTZ-AND-DUAL-GUARDS.md) and [seven-route exclusion](../moore_fixed_order_spectra_20261124/GEWIRTZ-SEVEN-EXCLUSION.md). In this model each of 57 branches is labelled by a fixed 56-element hyperoval orbit of (mathrm{PG}(2,4)). Each link is a permutation in the full Gewirtz action, whose two types preserve or exchange the projective point and line pencils. For any branch pair the direct link and 55 two-link routes must be sharply transitive, satisfying the operator constraint used by [Müller and Nagy](https://arxiv.org/abs/1005.1598). Point and exterior-line pencils each have size 16, same-type distinct intersections 4, and cross intersections 0 or 6. In particular the no-duality obstruction to the point-preserving action is inherited, not new. The earlier work proved, including the finite seven-route exclusion, that the number \(o_{ij}\) of exchanging routes belongs to \({10,13,\ldots,46}\). To get the rank statements below only \(o_{ij}\equiv1\pmod3\) and \(1<o_{ij}<55\) are needed.

Let \(S\) be the symmetric signed 57-by-57 direct-link matrix, zero diagonal and off-diagonal (+1/-1) according to type. Let \(B=S-I\) over \(\mathbb F_3\). We inherit \(B^2=0\), since \((S^2+S)_{ij}=56-2o_{ij}\) off-diagonal and the diagonal is 56. **New: \(8\le\operatorname{rank}B\le28\); if its rank is eight the induced nonsingular form must be nonsplit.**

First no two columns of \(B\) are proportional. If columns \(i,j\) have ratio \(\varepsilon\in{\pm1}\), the direct sign is \(-\varepsilon\) by the diagonal, and all 55 two-step signs are \(\varepsilon\). Thus the exchanging count would be 1 or 55. Rows are likewise projectively distinct. Restricting rows to \(r=\operatorname{rank}B\) independent coordinate columns is injective, also projectively. There are at most \(2^{r-1}\) projective all-nonzero vectors there, so \(r\ge7\). At \(r=7\), any extra coordinate is a linear form on these 7 coordinates. It must use at least two coefficients (else columns repeat). A form with \(k\ge2\) nonzero coefficients vanishes on a fraction
\[
                  (1+2(-1/2)^k)/3\ge1/4
\]
of independent binary sign vectors, by the three-root character filter; the same fraction holds projectively. Thus at most 48 projective rows could avoid zero in this extra coordinate, fewer than 57. This excludes rank seven. The upper bound follows from square-zero.

For the rank-eight refinement, a symmetric matrix of rank \(r\) over \(\mathbb F_3\) factors as \(YQY^{\mathsf T}\) with \(Q\) nonsingular symmetric, of size \(r\), and \(Y\) full column rank (restrict the underlying bilinear form to a complement of its radical). The 57 rows of \(Y\) are distinct projective lines of self-dot (-1) under \(Q\), with no mutually orthogonal pair. For a split form in dimension eight we may take \(Q=I_8\): it is split since each 4-dimensional coordinate block contains the isotropic plane generated by ((1,1,1,0),(1,-1,0,1)). The graph on projective self-dot (-1) lines with adjacency given by orthogonality has parameters ((1080,351,126,108)). The exact verifier lists all \(3^8\) vectors with normalized first nonzero coordinate and checks degree and common-neighbor counts for every pair. Its centered eigenvalues are \(27,-9\), and the Hoffman ratio bound gives independence at most \(1080\cdot9/(351+9)=27\), contradicting 57. The other form type and higher ranks are not excluded. Unlike the local pencil test, this rank constrains **all 1,596 branch signs simultaneously**; reversing the choice of point-line coordinates in individual branches only switches the signing and leaves rank and form type unchanged.

**Reproduction:** `python3 -B replay.py` verifies the apex address arithmetic against literal subset DP, the exact inverse against all trimmed words through length nine and the two prime-factor-size inputs, and the \(\mathrm{PG}(2,4)\) and ternary rank certificates. No graph, polygon field, or tournament is inferred just from a modular coincidence. The promising next step is to ask whether the allowed signed matrices at ranks 8–28 admit the *same* projective collineation/correlation placements on overlaps, rather than treating the sharp rows as unrelated.
