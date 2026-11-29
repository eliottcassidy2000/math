# Two Petersen graphs on twenty quintic torsion points

**PROVED.** Fix a positive gap \(h\). In the five-index Pollock construction with three integer directions, the two mod-2 index vectors describe a graph on the 32 square-sum circuit signatures. Odd gaps occupy two five-leaf stars. Even gaps give a Petersen graph on each of two ten-element sets. Every ordered Petersen edge can occur with the lower height in *any* prescribed congruence class. The twenty vertices of the two Petersen graphs identify equivariantly with the twenty nonrational torsion points of \(X_1(11)\) over its real quintic field. A six-site Pfaffian rule on their same underlying set gives a dodecahedron.

## Which five coordinates

In \(K=\mathbb Q(\zeta_{11})^+\) write \(b_i=\zeta^{2^i}+\zeta^{-2^i}\) for \(i\in\mathbb Z/5\). These are the five inverse pairs in the order \(\pm1,\pm2,\pm4,\pm3,\pm5\) modulo eleven. They are an integral basis: the ten powers \(\zeta^j\) for \(1\le j\le10\) form a basis of the full cyclotomic integer ring, and complex conjugation pairs them. The Frobenius at 2 rotates the five basis elements. Its order is five on signed pairs, so \(\mathcal O_K/2=\mathbf F_{32}\); in the full cyclotomic field the order is ten. The residue of \(\sum b_i=-1\) is 1, hence complementation of all digits is addition of 1. The established square-sum map assigns root labels \(2,\ldots,6\) to pairs \(\pm1,\ldots,\pm5\) and recovers the seventh-root bit by parity. We permute those five surviving coordinates into the basis order above. At order 29 every field element already has a single simple circuit witness. [Circuit theorem](../square_sum_fano_moore_trades_20261129/README.md) · [Cyclotomic field arithmetic, §6.6](https://www.math.ucla.edu/~sharifi/algebra.pdf)

Encode any five ordinary tetrahedral indices by \(\alpha=\sum x_i b_i\), with \(F(x)=(x^3-x)/6\). This encoding intertwines the two moments used by Pollock trades:
\[
 \operatorname{Tr}(\alpha)=-s,\qquad
 \operatorname{Tr}(\alpha^2)=11\sum x_i^2-2s^2,\qquad s=\sum x_i.
\]
Indeed the trace of \(\zeta^a+\zeta^{-a}\) is \(-1\) for a unit \(a\) and 10 for \(a=0\). Products of two basis elements split into their difference and sum labels. Thus the Gram matrix is \(11I-2J\). Equality of both ordinary index moments is equivalent to equality of both conjugate moments. One can recover each integer index from \(11x_i=\operatorname{Tr}(\alpha b_i)-2\operatorname{Tr}(\alpha)\). Positivity of the five indices and the tetrahedral height still use these recovered coordinates. The trace of \(F(\alpha)\) is a different cubic observable.

## Complete parity transition rule at a prescribed gap

Take positive \(u,v,w\) with \(uvw=h\), start \(t,y\ge2\), and record these *ordered* endpoint tuples:
\[
 (t,t+u+v,t+u+w,t+v+w,y)
 \quad\longrightarrow\quad
 (t+u,t+v,t+w,t+u+v+w,y).
\]
Allow every common permutation of the five positions. The four active differences are \((u,-u,-u,u)\). Their lower and upper first and second moments agree, and the change of the sum of \(F\) is exactly \(uvw\), by the third finite difference of a cubic with leading coefficient \(1/6\). Both ends are actual sums of five positive tetrahedral numbers. Reduce the indices modulo two in their labeled positions. [Earlier Pollock cube](../pollock_chanpak_literal_parity_cube_20261126/README.md)

| Gap | Lower masks that can occur | All non-loop transitions, in either direction | Loops |
|---|---:|---|---|
| Odd | 12 | Two disjoint stars on six vertices each | None |
| Even, \(8\nmid h\) | 20 | Two disjoint Petersen graphs | Every one of the 20 states |
| \(8\mid h\) | 32 | The same two Petersen graphs | Every one of the 32 states |

For three odd directions, all four active bits coincide at the lower end and all four change. If the unchanged fifth bit is 0, the allowed pairs are \(\varnothing\leftrightarrow[5]\setminus\{i\}\); if it is 1, they are \([5]\leftrightarrow\{i\}\). Both parities of \(t,y\) are available independently.

For directions of mixed parity exactly two of the four active bits are 1 at each end. If \(u\) is even the mask stays fixed. If \(u\) is odd, the two occupied active positions exchange with the other two. With a zero fifth bit, two weight-two masks are joined precisely when their two-subsets are disjoint. This is \(KG(5,2)\), the Petersen graph. Complementation gives the other copy on the weight-three masks. For each even \(h\) one can choose the directions \(1,1,h\) in either order, and use a common permutation to get any required edge or loop. Three even directions add the loops at the remaining 12 states, and are possible exactly for \(8\mid h\). In particular odd gaps give 20 directed transitions, gaps twice or four times an odd integer give 80, and multiples of eight give 92. This classifies the stated family and its fixed coordinate matching. Other Pollock representations can have other masks.

## Exact congruence freedom on each Petersen edge

**PROVED.** Fix any positive even \(h\), and any prescribed ordered edge or loop of either Petersen copy. For every \(m\ge1\) and residue \(r\bmod m\), infinitely many of these positive integer trades have lower height \(H\equiv r\bmod m\) and that exact pair of masks. For odd \(h\) the assertion holds on each ordered star edge with the single necessary restriction that the endpoint with all five bits 1, if present, must be congruent to zero modulo \(\gcd(4,m)\).

For odd modulus the [universal gap theorem](../pollock_universal_gap_congruences_20261129/README.md) allows arbitrary lower residue with any chosen factorization, by conditions on the four-index center \(A=2t+u+v+w\) and on \(y\). Since 2 is a unit at every odd prime, these are odd-modulus conditions on \(t,y\). Consequently one may impose independent dyadic conditions. A final simultaneous permutation supplies the requested labels.

At 2 a free even fifth index covers every residue, since \(F(2k)=(4k^3-k)/3\) is a bijection modulo every power of two: it induces the identity mod two and has odd derivative. A free odd fifth index gives precisely the multiples of four. Indeed \(F(1+4k)/4=k(1+6k+8k^2)/3\) also induces the identity mod two and has odd derivative. With an odd gap and odd filler, one set of five indices is entirely odd, giving the necessary restriction; the four active terms contribute a fixed class mod four for the specified direction, and the filler realizes every lift of it. Concretely, if all four lower active indices are even, \(F(2k)\equiv k\bmod4\) gives their total \(2t+u+v+w\equiv-h\bmod4\). If all four are odd the lower total is 0 mod four.

For an even gap use directions \(1,1,h\) ordered to make the first one odd for edges and even for loops. When the filler is odd, the four lower active indices as an unordered list are \((t,t+2,t+h+1,t+h+1)\). For \(t\) even their tetrahedral sum is \(t+1\bmod4\); for \(t\) odd it is \(t+h+1\bmod4\). Varying \(t\) through its four residue classes yields all four residues, with the two odd active positions reidentified by the common permutation. The odd fifth index supplies the other digits. CRT supplies arbitrarily large \(t,y\); increasing \(y\) in a common period gives infinitely many lower heights. The theorem concerns prescribed congruence and a prescribed gap; the lower integer itself is still free.

## Two elliptic pentagons joined by doubling

Write \(E=X_1(11)\), \(E(\mathbb Q)=C_5\), \(E(K)=C_{25}\). Choose a generator \(Q\) of the latter and put \(\sigma=\operatorname{Frob}_2\in\operatorname{Gal}(K/\mathbb Q)\). Then \(\sigma Q=[\gamma]Q\) for some \(\gamma=1+5c\) with \(c\not\equiv0\pmod5\). Every two-subset is uniquely \(\{i,i+j\}\) with \(j=1,2\) and indices taken modulo 5. Send it to \([j]\sigma^i Q\); send a weight-three mask to the negative of the point assigned to its complementary two-subset. The four types give four distinct residue cosets \(\pm1,\pm2\) of coefficients modulo five. This is a bijection onto \(E(K)\setminus E(\mathbb Q)\), intertwining Frobenius and negation with cyclic shift and complementation. It depends on the chosen generator and basis labeling. The [finite-field curve model](FIELD.md) gives a different and complementary characterization of the twelve odd-gap masks. [Quintic torsion calculation](https://doi.org/10.1017/S0017089514000421) · [Torsion action on the cosets](../elliptic_point_tournaments_4_10_11_20261129/README.md)

Write \(U_i=\sigma^iQ\) for neighboring-pair masks and \(V_i=2\sigma^i Q\) for diagonal-pair masks. Disjointness gives precisely
\[
 U_i\sim U_{i\pm2},\qquad V_i\sim V_{i\pm1},\qquad
 U_i\sim V_{i+2}.
\]
The inner and outer pentagons are both obtained by translating by the *same rational point* \(\Delta=[10c]Q\) and its negative. The matching between them is the elliptic endomorphism \([2\gamma^2]\) on the first coset. Its slope on rational differences is two, which changes the cyclic distance around the matched pentagons. Negation gives the second copy.

## Adding the sixth vertex puts the dodecahedron on these same points

Adjoin a rationally labeled root \(\infty\) to the five positions. Each unoriented non-loop edge of a Petersen copy gives a perfect matching of six labels: the two disjoint pairs and the pair from the omitted fifth position to \(\infty\). Equip the six labels with a tournament invariant under cyclic shift on the five positions, with all root spokes uniform, and use signed Pfaffian matching terms as in the [six-site theorem](../tournament_11_plus_4_petersen_pfaffian_20261129/README.md). In the cyclic pair convention \((i,i+j)\), signs are constant on each of the three edge orbits. The two pentagon-edge signs are opposite: for \(U_0,U_2\) the pairs are \((0,1),(2,3)\), while for \(V_0,V_1\) they are \((0,2),(1,3)\). The root partner is 4 both times and the arc products on the two same-type pairs are squares of a common sign. The permutation signs differ by one transposition. Cyclic rotation is even, so the calculation applies to every translate.

Choose the uniform spoke sign making the \(U\)-cycle term negative. A uniform choice of the \(V\)-leaf arc sign makes the matching positive without affecting the two pentagon signs. Retain the same elliptic points but let a negative Pfaffian term cross from the point to the opposite sheet. Equivalently on cosets \(\pm1\) join \(P\) to \(-P\pm\Delta\); on cosets \(\pm2\) join \(P\) to \(P\pm\Delta\); and keep the matching \(P\leftrightarrow[2\gamma^2]P\) from \(\pm1\). The outer vertices \(a_j=(-1)^jU_{2j}\), \(j\bmod10\), form a 10-cycle. Their matched vertices \(b_j=[2\gamma^2]a_j\) have edges \(b_j\sim b_{j\pm2}\). This proves that the graph is \(G(10,2)\), the dodecahedral graph, on all twenty nonrational points. Elliptic negation is its deck involution, and the Galois generator is a commuting fivefold rotation. The signed edges encode the Pfaffian lift of the Pollock incidences; an edge that exchanges sheets changes the weight of the mask and hence is not itself an even-gap Pollock transition.

## What the Fermat primes distinguish

The local reason for step two at five is \(2^2=-1\bmod5\). Five is the only odd prime with this identity, and the two distances in its pentagon give the two inverse pairs in \(C_5\). At the field level another period of four governs all Fermat numbers \(F_n=2^{2^n}+1\). At \(n=0\) the residue is 3 modulo 11. At \(n\ge1\) the exponents modulo ten cycle through \(2,4,8,6\), so the residues of \(F_n\) modulo eleven repeat \(5,6,4,10\). Thus whenever \(F_n\) is prime it splits completely in \(K\) exactly when \(n>0\) is divisible by four. At every other index it is inert. The five classical Fermat primes therefore give four inert cases and one split case (65537). This statement requires no assumption about later Fermat primes. On the distinguished characteristic-zero torsion points, Frobenius at an inert prime rotates all four nonrational cosets, and split Frobenius fixes them pointwise. At good primes different from five, prime-to-characteristic reduction preserves these individual points, so the residue action also measures their fields of definition on the reduced curve. The action on the distinguished points as a Galois set remains defined at five; the prime-to-characteristic argument does not cover reduction there.

**PROVED using six finite-exact initial counts.** For each good prime in the table and every \(k\ge0\), the *full* 5-primary subgroup in \(E(\mathbf F_{p^{5^k}})\) is cyclic of order \(5^{s+k}\).

| \(p\) | \(a_p\) | \(\#E(\mathbf F_p)\) | \(s\) | 5-primary growth over the first quintic step |
|---:|---:|---:|---:|---|
| 2 | −2 | 5 | 1 | 5 → 25 |
| 3 | −1 | 5 | 1 | 5 → 25 |
| 5 | 1 | 5 | 1 | 5 → 25 |
| 17 | −2 | 20 | 1 | 5 → 25 |
| 257 | −2 | 260 | 1 | 5 → 25 |
| 65537 | 288 | 65250 | 3 | 125 → 625 |

Here the four inert Fermat primes all start with the same 5-primary group as the rational curve. The split prime 65537 already has a 5-primary subgroup five times bigger than the entire characteristic-zero quintic torsion group. To see the entire tower from one base count, let \(\alpha,\beta\) be the roots of \(X^2-a_pX+p\). Modulo five these roots are \(1,p\), which differ for all six primes. Hensel's lemma therefore gives two distinct roots in \(\mathbf Z_5\), with \(\alpha\equiv1\) and \(\beta\equiv p\). For \(d=5^k\), \(\beta^d\not\equiv1\bmod5\) while \(v_5(1-\alpha^d)=v_5(1-\alpha)+k\) by binomial expansion. The Frobenius count \(\#E(\mathbf F_{p^d})=(1-\alpha^d)(1-\beta^d)\) proves the order formula. If \(p\ne5\), full rational two-dimensional 5-torsion would give a primitive fifth root of unity by the Weil pairing; but \(p^d\not\equiv1\bmod5\). In characteristic five the geometric 5-torsion has rank at most one. These facts prove cyclicity. At \(p=5\) the reduction on the distinguished global points also injects: the completion of \(K\) is unramified over \(\mathbf Q_5\) and the formal logarithm identifies the kernel of good reduction with the additive torsion-free ideal \(5\mathcal O\). [Sutherland, Frobenius point counts](https://math.mit.edu/classes/18.783/2023/LectureNotes7.pdf) · [Silverman, formal groups and reduction, Chapters IV and VII](https://doi.org/10.1007/978-0-387-09494-6)

The least tournament orders for the five Fermat-prime path counts are 3,4,6,8,11, respectively. The six-site occurrence of 17 is compatible with inert Frobenius; the field splitting computation distinguishes a different observable than minimum tournament order. [THM-4861, Fermat-prime least orders](../../../01-canon/theorems/THM-4861-the-five-fermat-primes-are-hamiltonian-path-counts-of-tournaments-with-least-orders-3-4-6-8-11-a-vertex-transitive-tournament-has-a-prime-count-only-for-c3-and-fermat-primes-are-free-vertices-of-the-prime-square-sum-graph.md)

**Reproduction.** Run `python3 pollock_masks.py` in this directory. It exhausts every ordered direction factorization, parity choice and simultaneous permutation at gaps 1 through 24; checks the dyadic address theorem at modulus 64 on eight gaps; and constructs both graphs on all 20 nonrational labels for every possible Galois multiplier \(c\).
