# A fourfold cubic branch chart from the first 25 primes

## The prime layers and the three independent square-sum cycles

**CITED.** The order supports of \(Fi_{22}\), the Baby Monster, and the Monster give successive layers
\[
 A=\{2,3,5,7,11,13\},\quad B=\{17,19,23,31,47\},\quad C=\{29,41,59,71\}.
\]
Their sizes in increasing support order are **6,5,4**. Their union is Ogg's list of fifteen primes at which every supersingular elliptic \(j\)-invariant is rational over the prime field. The group layers have additional modular interpretations using level structures. [ATLAS Fischer group](https://brauer.maths.qmul.ac.uk/Atlas/v3/group/Fi22) · [ATLAS Baby Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/group/B) · [ATLAS Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) · [Aricheta, supersingular elliptic curves and moonshine](https://arxiv.org/abs/1809.07421)

**FINITE-EXACT.** Use actual prime values as vertices, with distinct \(p,q\) adjacent if \(p+q\) is square. On \(A\) the edges are the matching \(2–7,3–13,5–11\). On \(B\) there is the path \(19–17–47\) and two isolated vertices; on \(C\) there is the matching \(29–71,41–59\). The full fifteen-prime graph is a tree. On the first 25 primes the giant component has 22 vertices and 24 edges, with \(37,43,67\) isolated. Two different integer-vertex constructions at the same index, \(Q_{25}\) and \(Q_{97}\), have respectively 32 and 258 edges. These follow the existing [THM-4860, first-25 prime graph](../../../01-canon/theorems/THM-4860-the-prime-square-sum-graph-is-bipartite-by-residue-mod-4-two-primes-1-mod-3-are-never-adjacent-chebyshev-bias-obstruction-to-prime-square-sum-paths-none-below-615731-and-the-25-primes-below-100-by-ogg-layer.md) and [three-index ledger](../square_birth_windows_20261103/LEDGER.md). The named layers supply the prime labels; the square-sum adjacency is a separate arithmetic test.

Choose the spanning tree of the giant component obtained by deleting the three particular chords \((47,53),(47,97),(61,83)\). It contains the Ogg tree. The corresponding fundamental cycles have lengths \(8,6,8\). In a three-sheeted graph cover, number the sheets at one vertex and transport the labels along the tree. Then the three chords alone carry permutations \((s_1,s_2,s_3)\) in \(S_3\). A change of starting labels acts by simultaneous conjugation. The graph cover is connected exactly when the three elements act transitively.

**PROVED.** There are precisely **28** connected covers with full \(S_3\) monodromy and **13** cyclic covers of this giant component, up to isomorphism over the fixed base. For any prescribed nonzero triple of permutation parities, there are \(3^3\) triples of those parities. Exactly three lie in an order-two subgroup instead of generating \(S_3\), one for each transposition used on every odd chord. Conjugation acts freely on generating triples, leaving \((27-3)/6=4\) classes per nonzero sign triple. For the all-even sign triple the two nonidentity 3-cycles give \((27-1)/2=13\) cyclic covers. The thirteen and twenty-eight count covers of the graph, whose construction requires fixing the three generators. They do not count elliptic quotients.

## Four geometric cubics, at most one rational cubic

The sign triple \((1,1,1)\) supplies a direct construction. Regard the chosen chord generators as small loops around the first three of four marked values on the sphere. The fourth loop has permutation \((s_1s_2s_3)^{-1}\), again a transposition. For a generating triple these are the branch permutations of a connected three-sheeted cover. Riemann–Hurwitz gives genus zero, as \(2g-2=-6+4=-2\). Equivalently the following explicit chart furnishes all four complex rational maps over any ordered four distinct values, up to source coordinate change.

Normalize the target values to \(0,\infty,1,\lambda\) and the unique ramified points above the first three to \(0,\infty,1\) on the source. The conditions on a cubic of the form \(z^2(Az+B)/(cz+1)\) are \(A+B=c+1\) and \(3A+2B=c\). They give
\[
 h_c(z)=\frac{z^2(2c+3-(c+2)z)}{cz+1},
 \quad v=-\frac{2c+3}{c(c+2)},\quad
 \lambda=h_c(v)=-\frac{(2c+3)^3}{c^3(c+2)} .
\]
Here \(v\) is the fourth critical point, found by differentiating. The quartic in \(c\) has discriminant \(-3[324\lambda(\lambda-1)]^2\), giving four distinct geometric solutions for every finite \(\lambda\ne0,1\). Over \(\mathbb Q\) with four individually rational branch values, the distinguished critical points are rational because each is unique in its fiber. Thus a cover over \(\mathbb Q\) corresponds precisely to a rational solution \(c\).

**PROVED.** There is **at most one** rational \(c\) over any such \(\lambda\). If distinct rational \(a,b\) had equal branch ratio, set \(t=2+3/b\) and \(rt=2+3/a\). Then \(r\ne1\) and \(a+2=r^3(b+2)\). Replacing \(a,b\) by \(3/(rt-2),3/(t-2)\) yields a quadratic in \(t\) with discriminant
\[
       (r-1)^2\big((r-1)^4-12r^2\big).
\]
Its leading coefficient \(2r(r^2+r+1)\) is nonzero for the admissible rational parameters. Consequently \(Y^2=(r-1)^4-12r^2\) has a rational solution. The only possible values of \(r\) on its smooth projective model are \(0,-1,\infty\). For the proof, at finite nonzero \(r\) put \(U=(Y+1-2r)/r^2\). Its equation is
\[
 (U^2-1)r^2+4(U+1)r+10-2U=0 .
\]
The discriminant in \(r\) is \(8((U-1)^3+8)\). Hence \(X=(U-1)/2\) and \(Z=(2(U^2-1)r+4(U+1))/8\) satisfy \(Z^2=X^3+1\). The rational points are the origin and \((-1,0),(0,\pm1),(2,\pm3)\). Substitution gives only \(r=-1\) among admissible finite nonzero values: \(U=-1\) gives no root, \(U=1\) gives \(-1\), and \(U=5\) gives \(0,-1\). For \(r=-1\) the original quadratic gives \(t=\pm1\), so \(\{a,b\}=\{-1,-3\}\), both over the excluded value \(\lambda=1\).

For completeness, the six-point assertion uses ordinary 2-isogeny descent. Translate \(X\) by one to get \(y^2=x(x^2-3x+3)\) with descent image \(\{1,3\}\), since \(x\ge0\) and the possible squarefree representatives divide 3. Its 2-isogenous curve has \(y^2=x(x^2+6x-3)\); \(-3\) occurs, and the other coset represented by \(-1\) would require \(N^2=-u^4+6u^2v^2+3v^4\) for coprime integers \(u,v\). Reduction modulo 3 forces \(3\mid N,u\), which gives a contradiction modulo 9. The descent formula gives rank zero. At 5 and 7 the point counts are 6 and 12, bounding the torsion by six, and the six displayed points exist. For positive and hostile controls, \(c=1\) gives \(\lambda=-125/3\), while \(\lambda=2\) has no rational cover since its four reductions are distinct at 5 and the ratio equation has no root even in \(\mathbf P^1(\mathbb F_5)\) over 2.

## Which pair collides at 53?

The rational branch-ratio function has three exceptional fibers. A collision over 0 comes from \(c=-3/2\) with multiplicity three or \(c=\infty\) with multiplicity one. Over 1 these two cusps are \(c=-3,-1\), and over infinity they are \(c=0,-2\). This follows from \(\lambda-1=-(c+1)(c+3)^3/[c^3(c+2)]\). In residue characteristic greater than three all six cusps stay apart. Close to a triple cusp the valuation of the branch difference is three times the parameter's depth; at the simple cusp it equals the depth. The rational map \(h_c\) itself has good degree-three reduction at the three triple cusps, with a new point of ramification index three. At the three simple cusps its reduced map after cancellation has degree two.

At primes \(p>3\) with \((-3/p)=-1\), a separated quartic fiber has odd Frobenius permutation and thus zero or two rational parameters. Six cusp preimages exhaust all exceptions. Exactly \((p-5)/2\) of the \(p-2\) separated values have two rational parameters. At 53 there are 24 such values; at 5 there are none.

**FINITE-EXACT at 53; PROVED for every rational height in this chart.** For the fixed seed \(D=t^{12}-33t^8-33t^4+1\) all 51 good cubic specializations of \(h_c\) give **zero** excess local multiplicity for \(E_6\) at 53. Here \(0,1,\infty\) are genuinely fixed branch values in the specified seed coordinate; translating the target changes this family. For the proof, write \(h=P/Q\) in the normalized form. At every good cubic class the degree-36 polynomial \(P^{12}-33P^8Q^4-33P^4Q^8+Q^{12}\) is separable. The old characteristic polynomial divides its genus-17 characteristic polynomial by pullback. Any gain needs \((X^2-14X+53)^4\) to divide the latter, since the seed contains exactly three local copies. The genus-17 Hasse–Witt test at the nonzero eigenvalue 14 leaves five values \(c=22,31,40,43,50\); integer Frobenius division excludes all five. Thus a rational gain at any height in this chart would require \(c=-1,-2,\infty\bmod53\). Reproduce with `gp -s 128M -fq ogg53.gp`.

There is a second obstruction for every simply branched non-Galois rational cubic. Its \(S_3\) Galois closure is a genus-one curve by Riemann–Hurwitz. Quotienting the closure by \(A_3\) gives the degree-two discriminant curve, also of genus one. The degree-three map between them is unramified and induces a rational isogeny on their Jacobians with a rational order-three kernel subgroup. This holds for conjugate branch values as well, since simple branching gives the full geometric monodromy. The Jacobians cannot be rationally isogenous to \(E_6\): at 7 the latter has trace zero and the Frobenius polynomial \(X^2+7\) is irreducible modulo 3. A least-degree rational isogeny from \(E_6\) to any rationally isogenous target has degree prime to 3, since a nontrivial 3-primary kernel would contain all of \(E_6[3]\). Hence such a target also has irreducible 3-torsion. Any fourth copy must come from the seed-twisted pullback. In the rational branch chart the discriminant curve is a quadratic twist of the Legendre curve; its four geometric 3-torsion lines give the four possible dual isogenies.

## Actual cubics with four prime branch values

**FINITE-EXACT.** Among the 12,650 four-subsets of the first 25 primes, **52** occur as the branch sets of a rational cubic. Only five of the 1,365 Ogg four-subsets occur:

| Ordered four branch points | Cross-ratio | Unique parameter |
|---|---:|---:|
| 5, 7, 13, 23 | 27/32 | −6 |
| 5, 11, 29, 59 | 27/32 | −6 |
| 11, 13, 19, 29 | 27/32 | −6 |
| 13, 23, 29, 31 | 27/32 | −6 |
| 17, 23, 41, 71 | 27/32 | −6 |

For sorted \(a,b,c,d\) compute \(K=(c-b)/(c-a)\) and \(\lambda=K(d-a)/(d-b)\). There are 4,045 distinct ratios. Outside the projective image of the rational branch-ratio function modulo any good prime, the ratio has no rational preimage. On the survivors the program factors the rational quartic and reads every rational root. For each resulting parameter \(k\) the map with the *actual* branch values is \(t=(b h_k-Ka)/(h_k-K)\). For example \(5,7,13,23\) gives \(t=(28h-15)/(4h-3)\) with \(h=z^2(4z-9)/(1-6z)\). Thus these cubics are specific maps in the original seed coordinate. At \(\lambda=27/32\) the quartic factors as \((k+6)(27k^3+148k^2+264k+144)\). The second factor has a simple root at 1 modulo 53 but no rational root. The two local candidates are genuinely different in their descent to \(\mathbb Q\).

All 52 prime quartets give **rank exactly three** for the seed twist. The first exclusions at 11 and 13 occur 50 and two times. No two of the first 25 prime values are equal modulo 53, so none of these original branch sets implements a collision there. For each of the five Ogg anchor triples retain the first three marked branch values and move the fourth using
\[
 k=53,\ 103/2,\ 50,\ 51,\ 52,\ 1/53.
\]
The fourth value approaches respectively the second, first, third, second, third, first marked value at 53. The first three exercise the triple-cusp branch, the last three the simple-cusp branch. For each anchor triple the case \(k=53\) is ruled out at 13 and all five other cases at 11. All 15 good triple-cusp reductions at 53 also have zero excess rational elliptic multiplicity. Every finite-field exclusion divided away the full old genus-five polynomial. These calculations test moving named branch points, not just the Legendre ratio. Run `python3 oggcharts.py` for the complete enumeration and genus-17 checks.

## The six Moser bridges and the three divisor shapes

For \(\zeta=e^{\pi i/3}\), the [two-grid construction](../e6_e7_hadwiger_moser_sheets_20261130/README.md) takes \(\Lambda=\mathbb Z[\zeta]\) and \(\rho\Lambda\) with \(\Re\rho=5/6\), \(\Im\rho=\sqrt{11}/6\). The unit-distance equation forces the unrotated vectors to be parallel since \(\sqrt{33}\) is irrational. The exact nonzero cross edges are \(x\leftrightarrow\rho x\) with \(x=m+n\zeta\) and \(m^2+mn+n^2=3\), giving **six edges** in the infinite pair of grids. All six can be cyclically ordered by their directions; pairing opposite directions gives an involution with three transpositions. Its isomorphism with the matching on the six core Ogg primes needs a labeling. There are \(3!2^3=48\) identifications of the two matchings. On six labeled flags a fixed matching admits eight other matchings with no common edge. The union with any of them is an alternating hexagon, and the two involutions generate a regular \(S_3\); there are four actual subgroups since each provides two choices of the second involution. The three Ogg square-sum edges and the six Moser cross edges therefore give an exact common *flag action* once the pairing of directions and a marking are specified. The Euclidean distances and the prime sums have distinct definitions. In particular the Moser cosine 5/6, used as a proposed ordered branch cross-ratio, has no cubic chart parameter even modulo 53.

For \(N\ge2\), let \(F,S,U\) count proper nontrivial divisors, squarefree ones, and prime ones. The [divisor balance classification](../session17_prime_shapes_20261020/PRIME_BALANCE_TETRAHEDRAL_BRIDGE.md) gives \(F=S+U\) exactly for \(p,p^3,p^2qr\) (distinct primes in the last profile). A literal cubic counterpart uses a nonzero root \(a\) of a separable irreducible cubic with three labeled roots \(a,b,c\). The profile \((2,1,1)\) marks \(a^2bc=(abc)a\), so all three root labels are recovered by dividing by their common, nonzero norm. The operation is equivariant for every permutation of the roots. Ordering the two singleton factors restores the six ordered flags. By contrast the cube label \(a^3\) can merge all three sheets: on \(z^3=t\) all three cubes equal \(t\), while the norm-marked values \(tz\) remain distinct. The latter example has non-Galois arithmetic extension over \(\mathbb Q(t)\) and cyclic geometric monodromy, so it is outside the four-simple-branch chart. This explains exactly which piece of the exponent pattern survives passage to cubic monodromy.

Run `python3 ogg.py` for the graph, degree-four branch map, descent identities and Moser shell controls.
