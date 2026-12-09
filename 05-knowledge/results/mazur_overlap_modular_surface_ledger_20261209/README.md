# Triangulating the Mazur fifteen: surface height, signed boards, and four pentads

Use \(C_n=\mathbb Z/n\) and \(D_m=C_2\times C_m\).
This builds on [Mazur's classification](https://www.numdam.org/item/PMIHES_1977__47__33_0/),
the [integral carry and Petersen discussion](../mazur_integral_defect_petersen_conic_20261209/README.md),
and the following genuinely different old readings:

| Archived reading | Groups or bins | What it remembers |
|---|---|---|
| [Isogeny seeds and E7](../mazur_rank_seed_hyperelliptic_20261130/README.md) | 5 odd, 10 even | Rational 2-point exists or not; parity is invariant under rational isogeny. Rank is preserved and the full graph classification gives seeds 1 and C2. |
| [Binary Moore columns](../moore_nested_torsion_list_codec_20261201/README.md) | 5 odd cyclic, 6 even cyclic, 4 noncyclic | The rational 2-rank \(\rho=0,1,2\); the five phase columns are auxiliary marks, not an intrinsic indexing of the torsion groups. |
| [Ordinary and converse tournament actions](../torsion_ogg_sporadic_tournament_atlas_20261208.md) | 5 unsigned, 3 converse-only, 7 neither | Faithful orientation symmetry sees \(v_2(|T|)=0,1,\ge2\), not 2-rank. The middle group is \(C_2,C_6,C_{10}\). |
| [Three K6 pentads](../moore_mazur_contacts_20261129/TORSION.md) | Noncyclic-plus-unit, excluded-K3-plus-unit, and orders at most four | Three different membership tests, two stars and one pentagon under the stated graph rules. |
| [PPVW and the two nines](../torsion_thresholds_square_sum_20261129/README.md) | 2 distinguished, 3 more, then 10 in bins 3+3+4 | A historical rank heuristic, not a torsion geometry or a rank bound. Its input is the height count exponent below. |
| [Ogg local probes](../cube_ogg_torsion_cut_code_20261203/README.md) | Nine signatures refined to 15 by the even-cyclic bit | Local divisibility \(|T|\mid p+1\) for the specified supersingular embedding test. It is not Ogg's list of primes equated to Mazur's list. |

The odd-by-even E7 and genus-two star model is worked out in the
[5+10 E7 shadow](../mazur_two_sectors_e7_genus2_20261130/README.md).
The latter already noted that the odd pentad cannot be a third star
alongside the two specific arithmetic stars. Section 3 below repairs
it without weakening their marked tests.

## 1. Why the K3 exclusion and the thinnest height bins agree

Let \(d(T)\) be the inverse exponent in the Harron–Snowden estimate
for curves of bounded naive height, so the count is of order \(H^{1/d(T)}\).
Their [table and universal-model calculation](https://websites.umich.edu/asnowden/papers/torsion-112013.pdf)
provide the numbers, not a rank statement. For the ten labels outside
\(\{1,C_2,C_3,C_4,D_2\}\), the universal elliptic modular surface is fine
and semistable, and its holomorphic Euler characteristic is
\[
                    \chi(\mathcal O)=d(T)/6.
\]
Here is why those five labels are exceptional. A stabilizer of the
marked smooth curve is possible for 1, C2 and D2 by inversion and
for C3 at the order-three automorphism of the j=0 elliptic curve.
C4 is fine on the smooth locus but has an irregular cusp:
\(-\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)\)
fixes \((1,2)\bmod4\). A negative unipotent can fix only points of
order dividing four: solving \(2y=0,\ 2x=-wy\) gives \(4x=4y=0\).
It cannot fix D4 either: fixing a point of order four then needs
\(y=2,\ w\) odd modulo four, incompatible with fixing all of E[2].
For the ten fine regular structures all cusp fibers are \(I_w\),
with widths \(w\), and no finite stabilizer survives (a nonidentity
automorphism of a smooth complex elliptic curve has fixed torsion of
exponent at most three). The sum of widths is the projective
modular index, half the SL2 index. The Euler characteristic of
the sheaf is the discriminant degree divided by 12, the usual
[elliptic modular surface formula](https://projecteuclid.org/journals/journal-of-the-mathematical-society-of-japan/volume-24/issue-1/On-elliptic-modular-surfaces/10.2969/jmsj/02410020.pdf).
For the fine regular rows \(d=[\mathrm{SL}_2(\mathbb Z):\Gamma_T]/4\)
by the universal model calculation (equivalently use the
[unweighted projective parameter formula](https://doi.org/10.1112/jlms.12564)).
For C_m the index is \(J_2(m)\), the number of primitive marked
points modulo m; for D_m it is \(2J_2(m)\), since the second
independent point of order two has two choices. This gives the
following exact grid:

| Universal \(\chi\) | Odd | Even cyclic | Noncyclic | \(d\) | historical PPVW band |
|---:|---|---|---|---:|---:|
| 1 | C5 | C6 | D4 | 6 | 5 |
| 2 | C7 | C8 | D6 | 12 | 3 |
| 3 | C9 | C10 | — | 18 | 2 |
| 4 | — | C12 | D8 | 24 | 2 |

A nonisotrivial complex elliptic surface with the same fine
marking pulls back the universal surface by its classifying
map. There is no automorphism of the marked smooth fibers
to twist the pullback. Semistability makes discriminant degree
multiply by the degree of the map (locally \(I_w\to I_{ew}\)),
so the universal \(\chi\) must divide the surface \(\chi\).
A constant fine classifying map gives the constant elliptic
surface after minimal extension, with \(\chi=0\), not a K3.
Thus the four \(\chi=3,4\) groups cannot occur even as marked
subgroups on a complex elliptic K3, which requires \(\chi=2\).
Conversely [Shimada’s classification](https://arxiv.org/pdf/math/0505140#page=3)
realizes the other eleven as exact torsion. This explains the
K3 intersection, not merely reproduces its membership list.

The [PPVW band](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf#page=22)
is the historical model output \(1+\lfloor24/d\rfloor\),
hence \(1+\lfloor4/\chi\rfloor\) here. Its bottom four labels
are exactly the four K3 exclusions because both tests use the
same modular degree on this sublist. This bridge neither proves
the heuristic nor identifies a K3 obstruction to rational rank.
The earlier audit notes known infinite exceptions to one original
rank prediction.

## 2. A precise overlap decoder

Across all fifteen types **the two intrinsic readings \((d,\rho)\)
separate every label**. Using the five small rows, \(d=6/5,2,3,4,3\)
respectively, verifies the part not shown in the grid. If d is
replaced by the coarse historical PPVW band, the only remaining
collision with \(\rho\) is \(C_{10}\) versus \(C_{12}\).
K3 eligibility cannot fix it because both fail; odd/even cannot
fix it because both are even. Signed tournament transport fixes
it immediately: \(C_{10}\) can reverse arrows, \(C_{12}\) cannot
act faithfully even with reversal (its order is divisible by four).
The tuple (band, 2-rank, signed sector) distinguishes all labels.
Each coordinate is needed in that coarse tuple: C5/C7 without
band, C8/D6 without 2-rank, C10/C12 without signed sector.

A separate natural split is by the odd part of the order,
\(1,3,5,7,9\), giving counts \(7,4,2,1,1\). Crossed with the
three 2-ranks its rows are \(1,1,1,1,1\), \(3,2,1,0,0\),
and \(3,1,0,0,0\), respectively. This reads actual group
factors rather than an imposed base-five position. Another
useful model is closure under subgroups: the six maximal
types are \(C_7,C_9,C_{10},C_{12},D_6,D_8\) under embedding.
The full list is their union of subgroup ideals, not six
disjoint sectors.

## 3. Four compatible pentads, but no universal binary chart

In the earlier three-pentad K6 model fix
\(A=\{1,D_2,D_4,D_6,D_8\}\) as pentagon \(012340\) and
\(B,C\) as stars at 0 and 1 (excluded-K3-plus-unit and
small-order respectively). The odd group pentad
\(O=\{1,C_3,C_5,C_7,C_9\}\) intersects each star twice
and meets A just on 01. If we insist on the same equal-degree
parity code, O therefore cannot be another star, but it **can**
be an even-degree pentagon. It must be 01 plus a path from 0
to 1 through three of the other vertices. Its internal vertex
words are exactly
\(245,253,254,354,524\), by excluding the four other A edges.
For each route there are five independent pairs of interchangeable
labels (A only, B only, C only, O only, and outside). There are
therefore **160** assignments modulo relabeling the six sites,
within this marked model (the earlier three marks alone allowed 1728).
The odd pentad becomes a second pentagon, not a competing star.

The five-plus-three signed-admissible labels contain this odd
pentagon, hence cannot simultaneously be an affine binary
half-space on these same fifteen duads. Any nonzero linear
functional on the even-subset quotient with symplectic pairing
is represented by a duad; its eight 1-labels are the edges of a
bipartite \(K_{2,4}\), which cannot contain a pentagon.
Thus identical counts can be made to fit separately, but the
glued arithmetic views constrain which fits are possible.

The replay checks the modular indices, the overlap decoder and all
five compatible routes. The original classifications remain the
input; the modular-surface divisibility and compatibility are what
the overlaps now explain.
