# Reading a tournament's switch profile from two walks on the dodecahedron

**PROVED, using the finite classification at order six.** Once the sheet labeled positive over each Petersen vertex is retained, the signed totals for walks of lengths **one and two**, from any one fixed root of the tournament construction, recover its whole even-switch Hamiltonian-path multiset. The first total is twice the tournament Pfaffian. The second counts the four-site diamonds containing the root. The underlying dodecahedron is the same throughout. [Inherited cover and six-class enumeration](../tournament_11_plus_4_petersen_pfaffian_20261129/README.md) · [Exact replay](platonic_walks.py)

## The signed adjacency and its two three-dimensional representations

Orient the five leaf labels in their specified order. In the basis \(e_i\wedge e_j\), \(i<j\), for \(\Lambda^2\mathbb R^5\), put \(u=\sum_i e_i\). Let \(B\omega=*(u\wedge\omega)\), where \(*\) takes the oriented orthonormal basis element of a subset to the signed basis element of its complement. Two disjoint pairs have one remaining label, and the matrix entry of \(B\) is exactly the sign of the ordered list consisting of that label and the two oriented pairs. Other entries vanish. Thus \(B\) is the background signed Petersen adjacency. For a normalized five-leaf tournament sign vector \(t\), its signed cover matrix is \(B_z=P\,\mathrm{diag}(t)B\,\mathrm{diag}(t)\), where \(P\) is the product of the five root-spoke signs. Relabeling the root to the start also contributes its permutation sign if an oriented Pfaffian in the original order is desired.

Let \(C\) be the oriented vertex-edge incidence matrix of \(K_5\), so its \(ij\)-column is \(e_j-e_i\). This is contraction with \(u\) on two-forms. Splitting forms according as they contain \(u\) or lie entirely in \(u^\perp\) gives
\[
 B^2=5I-C^\top C,\qquad B^3=5B .
\]
The kernel \(u\wedge u^\perp\) has dimension four. On \(\Lambda^2 u^\perp\) the operator is \(\sqrt5\) times the four-dimensional Hodge star, with two three-dimensional eigenspaces. A permutation of the five leaves conjugates \(B\) to its sign times \(B\); the even group \(A_5\) preserves each of these spaces, and an odd relabeling exchanges them.

The projection \(E_+=(B^2/5+B/\sqrt5)/2\) gives twenty unit vectors \(\pm E_+e_{ij}/\sqrt{3/10}\). Neighboring sites of the positive-voltage lift have dot product \(\sqrt5/3\), and distinct nonantipodal, nonneighbor duads give dot product \(\pm1/3\), or \(-\sqrt5/3\) across the wrong sheet of an adjacent duad. These values follow entrywise from the projection formula. On a lifted pentagon consecutive vectors have dot product \(\sqrt5/3\) and second neighbors \(1/3\), by the unique intervening two-step route. Their sum gives a supporting face normal: each of the five has dot product \(1+2\sqrt5/3+2/3\) with the sum; any other site has at most one neighbor on that face by girth five, hence dot product at most \(\sqrt5/3+4/3\). The equal chord lengths on its circle give a regular pentagon. The twelve pentagons of the inherited dodecahedral graph give all faces, as they already supply the closed dodecahedral boundary. Their normals form the dual icosahedron. In particular the twelve normalized normals lie on six antipodal lines with absolute mutual inner product \(1/\sqrt5\). The replay obtains this directly from the 12-by-12 Gram matrix. [Earlier conic and six-face model](../pythagorean_form_conic_graphs_rp_margin_20261018.md)

## Two measurements suffice to recover the whole path profile

For \(j\ge1\) let \(S_j=\mathbf1^\top B_z^j\mathbf1\). Each walk contributes \(+1\) if it preserves the preferred sheet and \(-1\) if it exchanges sheets. The recurrence is \(S_{j+2}=5S_j\) for \(j\ge1\). The first two numbers are
\[
 S_1=2\,\mathrm{Pf}(A),\qquad S_2=50-\|Ct\|^2=10+8d_r ,
\]
where \(d_r\) counts the cyclic triples in the switched five-leaf tournament. Indeed, if \(b_i\) is its outdegree, the incidence norm is \(\sum_i(2b_i-4)^2\), and exactly \(\sum_i\binom{b_i}{2}\) triples are transitive. Equivalently \(d_r\) counts the diamonds of the six-tournament containing the root. A diamond comprises a cyclic triple together with a point dominating or dominated by it. Its skew four-site Pfaffian has absolute value three, all other four-site Pfaffians have absolute value one, and switching the root to a source makes this test immediate. [Prior four-site Pfaffian characterization](../degree_polynomial_tournament_f1_bridge_20261127/README.md) · [Tournament-determinant source](https://arxiv.org/abs/2408.06992)

A leaf-arc reversal negates its three incident signed terms. Its change in the Pfaffian has magnitude six exactly when the three signs agree. Since the squared row sum of \(B_z\) is then nine, and otherwise one, **\(d_r\) is exactly the number of leaf reversals of magnitude six**. A reversal of any arc, including a spoke, has this magnitude precisely when the complementary four-site tournament is a diamond, by Pfaffian expansion on that arc.

The table uses the six [classified representatives](../tournament_11_plus_4_petersen_pfaffian_20261129/replay.py) under all cuts, permutations and global reversal. Their two even-cut halves have equal Hamiltonian-path multisets. The three right-hand columns below require only the indicated six representatives and their six root choices. The labeled arc mask convention is that of the original census.

| Mask | \(|S_1|/2\) | Total diamonds | Possible \(S_2\) at any root |
|---:|---:|---:|---|
| 0 | 1 | 0 | 10 |
| 64 | 3 | 3 | 18, 34 |
| 128 | 1 | 4 | 26, 42 |
| 320 | 5 | 5 | 34, 50 |
| 1280 | 9 | 6 | 42 |
| 1312 | 7 | 6 | 42 |

The sets of measurement pairs are disjoint. This proves the claimed inverse for the switch profile. A particular tournament still requires a switch position to determine its count. For example an identical signed cover in an even-cut orbit occurs at both 1 and 45. This gives the exact resolution and the limit of using the two measurements for Chan–Pak.

There is a separate six-cycle measurement in the **105** unordered pairs of Pfaffian terms. Forty-five pairs share one matching edge; the others are the sixty undirected Hamiltonian six-cycles of \(K_6\). If \(D\) is the total number of diamonds, shared pairs contribute \(4D-15\) to the sum of pair products: on each complementary four-set their sum is \((\mathrm{Pf}_4^2-3)/2\). For disjoint matchings the product of signed terms is minus the product of arc signs around their union, since the two alternating matched orders differ by a cyclic shift of six positions. Expanding the square of the full Pfaffian yields
\[
       \sum_{C\text{ undirected Hamilton six-cycle}}\ \prod_{ij\in C}a_{ij}
                =\frac{8D-15-\mathrm{Pf}(A)^2}{2}.
\]
The factors in each product follow either direction around its cycle. Reversing all six factors leaves the sign unchanged. The displayed sum measures parity of arc agreement on an undirected six-cycle, a different statistic from counting directed Hamiltonian paths.

## How eleven mediates a golden link from 13 to 4

A five-cycle \(R\) of the leaves has traces \(\phi=(1+\sqrt5)/2\) and \(\psi=(1-\sqrt5)/2\) on the two three-spaces, in some order. Their sum is one because \(R\) has trace zero on the full ten-space and trace minus one on the kernel. Their difference up to sign is \(\sqrt5\), since \(\operatorname{tr}(RB)=\pm5\); the general proof is given below. These are the two icosahedral rotation characters. Consequently their \(j\)th tensor powers have traces \(\phi^j,\psi^j\); the normalized difference is \(F_j\), the sum \(L_j\). At \(j=2,4,8,10\) the difference produces the four positive triangular Fibonacci values \(1,3,21,55\). At \(j=5\) the sum is \(11\). These tensor powers distinguish the fifth Lucas number from the trace of the identity operation \(R^5\). [Ming's triangular Fibonacci theorem](https://fq.math.ca/Scanned/27-2/ming.pdf) · [Earlier golden quintic resolvent with coefficient 11](../planar_quintic_s5_petersen_resolvent_20261019.md) · [Icosahedral rotation representations](https://sites.math.rutgers.edu/~goodman/pub/symmetry/appg.pdf)

**PROVED rigid modular link.** In a field, \(x^2,x^3\) are the roots, with multiplicities, of \(y^2-y-1\) if and only if the characteristic is eleven and \(x=2\). Their sum and product impose \(x^3+x^2-1=0,\ x^5+1=0\). Elimination is exact over the integers:
\[
 (x^5+1)-(x^2-x+1)(x^3+x^2-1)=2-x .
\]
At \(x=2\) the first constraint is \(11=0\); conversely both hold in characteristic eleven. Thus modulo 11 the label \(13\) is the unique field element \(2\) which generates the two golden traces in these consecutive powers: \(13^2=4,\ 13^3=8\). The signed adjacency eigenvalues \(\pm\sqrt5\) there are \(4,7\). This supplies an arithmetic operation linking 13 and 4, with the modulus forced by the operation. The operation itself is an extra choice when comparing to the Monster valuation cycle.

## The same operator at Fermat primes and at 105

**PROVED.** Take \(m=4k+1\), \(k\ge1\), leaf labels and \(r=2k\). On \(\Lambda^r\mathbb R^m\) the operator \(B=*(u\wedge\cdot)\) is the signed adjacency of the Kneser graph on disjoint \(r\)-subsets, with sign of the oriented word (omitted label, first subset, second subset). Its kernel is \(u\wedge\Lambda^{r-1}u^\perp\). Its two other eigenvalues are \(\pm\sqrt m\) on spaces of dimension \(\frac12\binom{m-1}{r}\) each, by the middle-degree Hodge star on the even \(4k\)-dimensional space \(u^\perp\).

For a tournament on \(m+1\) sites, switch its root to a source; let \(f_U\) be the Pfaffian of its normalized principal minor on \(U\), and \(P\) its original spoke product. With root first in the orientation,
\[
                 \mathrm{Pf}(A)=\frac{P}{\binom{2k}{k}}\ f^\top B f .
\]
Indeed for the leaf two-form \(\omega\), \(f=\omega^k/k!\) in the indicated orthonormal basis, and wedging two copies gives \(\binom{2k}{k}\omega^{2k}/(2k)!\). Wedging \(u\) restores the normalized rooted Pfaffian. For \(k=1\) the weights \(f_U\) are single arc signs. For larger \(k\) their magnitudes can differ, so this extension is a weighted quadratic form rather than another literal dodecahedral cover.

For an \(m\)-cycle \(R\), the two eigenspace traces are \((1\pm\sqrt m)/2\). On their direct sum \(\Lambda^r u^\perp\) the trace is one, by the coefficient of \(t^r\) in \((1+t^m)/(1+t)\). To compute \(\operatorname{tr}(RB)\), only \(r\)-subsets disjoint from their rotated image contribute. These are precisely the \(m\) largest independent sets of the odd cycle, each identified by its unique adjacent pair of omitted sites. The trace summands have the same sign, since \(R\) commutes with \(B\) and cyclically permutes the contributing exterior basis lines. Each summand is \(+1\) or \(-1\); hence \(|\operatorname{tr}(RB)|=m\). With \(B\) zero on its kernel this gives the trace difference claimed.

At \(R^j\) with \(\gcd(j,m)=1\), relabeling by multiplication by \(j\bmod m\) conjugates \(R\) to \(R^j\), and preserves or reverses the two traces according to its permutation sign. At odd primes this is the Legendre symbol by Zolotarev's lemma. For a nonunit exponent with \(g=\gcd(j,m)>1\), the \(g\) odd cycles on the leaf labels can accommodate only \((m-g)/2<r\) independent sites, so the two traces coincide. This identifies precisely the rotations that carry the quadratic character difference even at composite \(m=105\). The same computation gives \(\sqrt{17},\sqrt{257},\sqrt{65537}\) at the larger known Fermat primes. At a Fermat prime \(p\), the full cyclotomic degree \(p-1\) is a power of two, so this quadratic trace is one constituent of the radical field used in constructing the regular \(p\)-gon. Its mere appearance also at \(m=105\) does not establish constructibility there. [Zolotarev's theorem](https://msp.org/pjm/1973/45-2/pjm-v45-n2-p03-p.pdf) · [Prior Fermat and Platonic work](../chanpak_fermat_solids_seams_20261122/README.md)

**Odd middle degree.** The same exterior operator is defined for every odd \(m=2r+1\). For odd \(r\), interchanging the two \(r\)-subsets changes the sign, so now \(B\) is skew-symmetric. On \(\Lambda^r u^\perp\) its square is \((-1)^r mI\); the two eigenspaces are complex conjugates in this case. For a full \(m\)-cycle their unordered traces are
\[
       \left\{\frac{(-1)^r+\sqrt{(-1)^rm}}2,\ 
                    \frac{(-1)^r-\sqrt{(-1)^rm}}2\right\}.
\]
The independent-set calculation for \(|\operatorname{tr}(RB)|\) is unchanged, and the coefficient of \(t^r\) in \((1+t^m)/(1+t)\) is \((-1)^r\). Thus the odd members of the first six primes select the signed discriminants \(-3,5,-7,-11,13\). This explains precisely which levels carry real golden-type characters and which carry an imaginary conjugate pair in this construction. The tournament Pfaffian quadratic pairing of equal minor sizes above requires even \(r\).

Run `python3 -B platonic_walks.py` in this directory. It checks the incidence identity, all twelve face normals, the six signature rows at every root, the weighted minor identity at orders 6, 10 and 14, and axis traces at all five odd primes through 13 as well as \(9,17,21,105\).
