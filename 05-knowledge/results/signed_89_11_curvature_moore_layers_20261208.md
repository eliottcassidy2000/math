# The signed 89/11 clock and what the 3-to-5 curvature transition retains

This merges [the three-to-five duality and Berggren leg swap](three_to_five_duality_berggren_platonic_petersen_faces_20261208.md), [the sharp Petersen filling](petersen_fermat_pollock_sharp_fills_20261208/README.md), [the 5–6–7 flag carriers](geometry_567_flag_carriers_20261004.md), [the Moore spectral simplex](golden_quintic_moore_simplex_dimensions_20261207/README.md), and [the duality/hexagon work](prime_hexagon_duality_square_twin_wheel_20261208.md). Below “dimension,” “degree,” “angle denominator,” and “number of reflection choices” are different coordinates.

## 1. A signed Fibonacci reframe, not just the congruence \(89=-11\bmod100\)

Take \(M=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\). Then
\[
 M^{11}=\begin{pmatrix}144&89\\89&55\end{pmatrix},\qquad
 C=\begin{pmatrix}-144&1\\-89&0\end{pmatrix}.
\]
In fact \(M^{11}=-CMC^{-1}\) modulo 200, hence modulo 100. To prove it put \(B=-M^{11}\), \(v=e_1\), and \(C=(Bv,v)\). The trace of B is \(-199=1\bmod200\) and its determinant is \(-1\); its characteristic equation gives \(B^2=B+I\). Thus \(BC=CM\) and \(\det C=89\) is a unit. Consequently decimating Fibonacci matrix time by 11 is one reframe plus a factor \((-1)^k\) at time k. If one asks for equality up to conjugacy over any modulus, trace already forces that modulus to divide 200; all divisors of 200 work. This is an exact signed-versus-projective distinction, not a claim that the unmarked decimal residue alone determines the clock.

Since \(89=F_{11}=8^2+5^2\), the primitive Pythagorean triple is \((39,80,89)\). In general successive Fibonacci parameters \(F_{j+1},F_j\) give hypotenuse \(F_{2j+1}\), with odd-leg expression \(F_{j-1}F_{j+2}\) when the parameters have opposite parity. The identity follows from the Fibonacci addition laws. At 89 the square-grid quarter-turn can be taken as \(8/5=55\bmod89\), which is also the scalar of \(M^{11}\bmod89\). Indeed \(55^2=-1\bmod89\). The Fibonacci linear and scalar-quotiented orders here are 44 and 11. At 11 the respective orders are both 10 and there is no Gaussian quarter-turn. Both primes are inert for the Eisenstein lattice (both are 2 mod 3); only the square chart splits at 89. Finally \(2^{11}-1=23\cdot89\) and \(2^8=-11\bmod89\), so the marked doubling order is 11 and the order of multiplying by 11 is 22. Having a Gaussian quarter-turn is far weaker than full polygon constructibility: a regular 89-gon is not constructible, since \(89-1=8\cdot11\) is not a power of two.

## 2. A three-geometry clock, with a hidden carry on each flank

For the roots of unity of order q, Frobenius at p multiplies the oriented exponent by p. On real trace addresses \(\zeta_q^j+\zeta_q^{-j}\) it keeps only p modulo division by ±1. Thus for q=5,6,7:

| q | \((2,3,q)\) excess in units of \(\pi\) | order of 11 on oriented primitive q-roots | order of 89 | orders on trace addresses |
|---:|---:|---:|---:|---:|
| 5 | \(1/30\) | 1 | 2 | 1,1 |
| 6 | 0 | 2 | 2 | 1,1 |
| 7 | \(-1/42\) | 3 | 6 | 3,3 |

At 5 the two real trace actions agree while the full cyclotomic splitting differs (four linear factors vs two quadratics). At 7 the real trace actions are inverse 3-cycles on the three primitive trace addresses, while the full cyclotomic factors are two cubics vs one sextic. At 6 the actions already agree on the oriented roots. These are signed observations of rotation data, not metrics on finite fields.

The flanks have **exactly two digits** of the corresponding comparison:
\[
 11+89=100=4\cdot5^2,\qquad 11\cdot89+1=980=20\cdot7^2,\qquad 11\cdot89-1=978=6\cdot163 .
\]
Thus the two trace actions on primitive \(5^j\) roots coincide for \(j=1,2\) and first separate at \(j=3\). Their common order stays \(5^{j-1}\) at every precision (use \(11-1=10,\ 89+1=90\) and lifting the exponent). At \(7^j\) their trace actions are inverse for \(j=1,2\), first fail to be inverse at \(j=3\), and nevertheless both have order \(3\cdot7^{j-1}\) for all j, from \(v_7(11^3-1)=v_7(89^3+1)=1\). At 163 the full phase is inverse with plus sign. On the flat-side radix 3 the agreement already ends at 9: the trace orders there are 3 and 1. This gives a precise repeat of the structural lesson from the [27-clock](twin_sandwich_27_projective_odometer_20261206/README.md): even orders at every level can agree while the actual third-digit transport disagrees. The numerical 20,49,163 marks arise from products here; no aliquot or Moore existence implication is made.

## 3. The cubic Moore jump really is a new constraint

At degree two every \(C_{2D+1}\) attains the Moore bound at diameter D. At fixed diameter two there is just \(C_5\). At degree three and diameter two an elementary proof isolates Petersen: around a root take three branches, each with two leaves. The links between each pair of branches must be a matching, by the unique common-neighbor rule for distance two. Label the two leaves in each branch by 0 and 1. The three matching bits must have **odd sum**, or going around the three branch pairs would give two triangles; after relabeling the two leaves in individual branches all odd assignments agree. The six leaves now form a single \(C_6\), the connected two-sheeted lift of the triangle of branches. Added to the rooted three-branch tree this is precisely Petersen (existence is also witnessed by \(KG(5,2)\)). So the jump is from an arbitrary odd cyclic length to a fixed local nontrivial holonomy, not from an angle arity to a graph degree. The local spectral neighbor simplex has dimension one for C5 and two for Petersen. The higher-degree/diameter restrictions come from [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) and [Damerell](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/on-moore-graphs/7493026A705CB99FF75E46AE47FB06AA), not from stopping a Berggren tree.

Here is a short non-enumerative proof of the two labeled Petersen face atlases in the earlier packet. In \(G(5,2)\) there are the outer and inner pentagons O,I, and ten mixed pentagons, each using two spokes. Let \(A\) count selected mixed faces with adjacent spoke indices mod 5, and \(B\) count those at distance two. Type A uses one outer and two inner edges, type B two outer and one inner. Using two faces per edge forces
\[
 A+B=5,\qquad 5O+A+2B=10,\qquad 5I+2A+B=10.
\]
Thus \(A=5(1-I),B=5(1-O),O+I=1\). The only choices are O plus all five type A faces, or I plus all five type B faces; each meets the individual edge equations by rotation. A vertex link is a triangle, so both are surfaces of Euler characteristic 1. Gluing the spherical {5,3} pentagons gives the projective plane with round orientable double, the dodecahedron. The graph automorphism \(u_i\mapsto v_{2i},v_i\mapsto u_{2i}\) swaps the atlases, so the action of \(S_5=\operatorname{Aut}(\mathrm{Petersen})\) on these two choices is its sign. This concrete spherical lift is just the dodecahedral member of the five, not a fabrication of all five solids from a cubic graph.

For the geometric three-to-five rule, \((2,p,q)\) has normalized Gram determinant \(1-\cos^2(\pi/p)-\cos^2(\pi/q)\). The zero boundary is the same circle on which unit Pythagorean coordinates live; its three discrete flat regular samples \((p,q)=(3,6),(4,4),(6,3)\) are not those rational points. Positive determinant selects the five Platonic pairs. The map back to three is exactly preservation of the sign of \(q-p\): tetrahedron above square, octahedron/icosahedron above triangle, cube/dodecahedron above hexagon. The two arms split and the fixed center stays solo. For p=3 the choices q=5,6,7 cross the Gram boundary; the rational Berggren conic and the integer angle test still solve different classification problems. Prime odd constructible cycles select precisely Fermat primes, by Gauss–Wantzel, not a bound of five on their number.

## 4. A polyhedral sum where curvature is an actual coefficient

Let a closed triangulated surface have \(V,E,F,\chi\). Make the standard r-fold triangular subdivision of every face, with matching edge subdivisions. Its vertex count is
\[
 L(r)=V+E(r-1)+F\binom{r-1}{2}=\chi+\frac F2r^2\quad(r\ge1),
\]
because \(2E=3F\). Hence summing shells gives the exact cubic
\[
 \sum_{r=1}^n L(r)=\chi n+\frac F{12}n(n+1)(2n+1).
\]
This works on either Petersen projective atlas after triangulating the six pentagons (\(F=18,\chi=1\)), and on its orientable double (\(F=36,\chi=2\)); compare the unrelated but numerically matching simplex ranks 18 and 36. With the identically triangulated face data, the cover doubles every shell, not just its leading coefficient. Flat torus has \(\chi=0\); negative Euler characteristic contributes a negative linear correction without changing the leading shell exponent. For the five Platonic surfaces with each polygon triangulated without adding interior vertices, \(F=4,8,12,20,36\) in tetrahedron/octahedron/cube/icosahedron/dodecahedron order, with the same \(\chi=2\). This is a concrete geometry-to-additive-cubic dictionary, but these are cumulative boundary counts, not automatically the standard Pollock solid sequences. The universal curvature term cannot by itself select the individual summand budgets or turn a signed decomposition into a positive one.

## 5. The same signed pair gives a positive-weight local-duality test

In the [Gestalten test program](gestalten_absolute_artin_shtuka_first_sector_20261208.md) one can now use 11 and 89 as reflected *good-prime / bad-prime* roles, independently of the cyclotomic rotations above. In the rational family \(E_t:y^2+xy=x^3+t\), the following pairs have the same smooth reduction at the selected other prime, and split multiplicative \(I_1\) at the displayed bad prime:

| Bad p | Held good \(\ell\) | two parameters t | common \(a_\ell\) | change in unit readout mod \(p^2\) |
|---:|---:|---|---:|---:|
| 11 | 89 | 11, 118470 | −7 | \(11\) modulo 121 |
| 89 | 11 | 89, 7754748 | −4 | \(979=11\cdot89\) modulo 7921 |

Proof: choose \(t_0=p,\ t_1=p+\ell p^3\); the two discriminants \(-t(1+432t)\) have valuation one at p and the tangent directions at the node are \(y=0,y=-x\). At \(\ell\) the reductions coincide and are smooth; direct point counts are 97 at 89 and 16 at 11. The Tate parameter satisfies \(q(t)=-t+O(t^2)\) as the formal inverse of \(1/j(q)\) ([Conrad's Tate uniformization notes](https://virtualmath1.stanford.edu/~conrad/248BPage/handouts/modularcurves.pdf#page=44)). Hence \(q(t_1)/q(t_0)=1+\ell p^2\bmod p^3\). Its class is zero in principal units modulo pth powers but nonzero modulo \(p^2\)-th powers; on the valuation part both parameters have valuation one. The first different layer in the marked Tate extension of the p-power torsion is \(p^2\), while every prime-to-p Tate extension is unchanged at the bad prime, because principal units are divisible at such primes. Pair the Kummer extension with the character \((\log_p/p)\bmod p^2\) of \(\mathbb Q_p^\times\), with \(\log_p(p)=0\). This gives exactly the displayed unit difference (up to the common reciprocity convention). It is an elliptic version of “same distinct-prime readout, different repeated-prime square”; equality of all global Euler polynomials is not claimed. This also identifies different filtration data, not a difference of conductor or monodromy rank.

The recurring constraint across the three constructions is precise: a trace can see a whole scalar period without seeing its signed lift; a graph can see every edge without selecting its face atlas; a held Euler factor and even a shallow torsion square can miss the next extension digit. None of those omissions is repaired by matching the counts of 3, 5, or 7.
