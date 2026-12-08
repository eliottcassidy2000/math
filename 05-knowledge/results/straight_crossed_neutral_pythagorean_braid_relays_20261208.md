# Straight, crossed, neutral: rational triangles and a two-sheet braid lift

This extends the [natural-number bucket atlas](metagraph_natural_bucket_atlas_even_odd_20261208.md), the [opposite-duad square](disjoint_duad_square_six_vertex_bypass_20261208.md), and [fourth-power sampling](fourth_power_sampling_and_counterexamples_20261203/README.md). The coherent lift below is a choice of decoration of the aggregate relay, not an intrinsic tournament invariant or a claim that its strands are already embedded in a knot.

## 1. The two composition laws

Let \(s,c\ge0\), \(s+c>0\), be straight and crossed counts in a marked two-sheet link and \(P\) the swap. The count matrix is \(sI+cP\). Serial gluing keeps
\[
(s,c)\star(s',c')=(ss'+cc',sc'+cs').
\]
The sum \(s+c\) and the difference \(s-c\) multiply separately. After normalization the contrast \(r=(s-c)/(s+c)\) multiplies. Its signs (straight-dominant, neutral, crossed-dominant) form the multiplicative monoid \(\{+1,0,-1\}\); neutral is absorbing. At the level of *distributions* a normalized neutral gate is idempotent. On the signed metagraph these signs depend on the sheet frame at open endpoints but their product on a closed supported circuit does not.

The marked coherent completion chooses
\[
U=\frac{\sqrt{s}\,I+i\sqrt{c}\,P}{\sqrt{s+c}}=\cos\theta\,I+i\sin\theta\,P.
\]
On the two distinct sheet labels, squaring the entry magnitudes reproduces the normalized count relay. On a tensor representation with \(P\) the factor flip it reproduces the same two outcome probabilities on distinct basis colors. The spectral phases of \(U\) are \(e^{\pm i\theta}\); the relative phase is
\[
z=e^{2i\theta}=\frac{s-c+2i\sqrt{sc}}{s+c}.
\]
Coherent gluing multiplies \(z\), not its real part: the latter operation would omit the mixed term \(-\Im z\,\Im z'\). For two neutral gates with the same phase, \(U^2=iP\) is crossed. For opposite phase, \(UU^{-1}=I\) is straight. Logging the two local count matrices cannot distinguish the two outcomes.

## 2. Pythagorean and periodic classifications

The coherent relay yields the signed triangle \((s-c,2\sqrt{sc},s+c)\), since its two legs have squared sum \((s+c)^2\). Its first leg is the signed contrast before normalization; the second is what can interfere. The legs are rational exactly when \(sc\) is a square. Every primitive positive triple occurs by taking \(s=a^2,c=b^2\) in Euclid parameters \(a>b\) of opposite parity and coprime. For instance \(9:1,16:1,64:1\) give \((4,3,5),(15,8,17),(63,16,65)\) after reduction. Their phase \(z\) is rational on the circle and none has finite order. The rational parameter \(t=\tan\theta\) is the amplitude ratio, not the count odds: the latter equal \(t^2\).

In fact all possible finite projective orders for rational count odds can be classified. If \(z\) is a root of unity then \(z+z^{-1}=2r\) is a rational algebraic integer with absolute value at most two. Conversely all five possibilities occur:

| Straight:crossed | Relative phase | Projective order |
|---|---|---:|
| \(1:0\) | \(1\) | 1 |
| \(3:1\) | \(e^{i\pi/3}\) | 6 |
| \(1:1\) | \(i\) | 4 |
| \(1:3\) | \(e^{2i\pi/3}\) | 3 |
| \(0:1\) | \(-1\) | 2 |

On the rational **triangle** subfamily only \(1,-1,i\) remain in the positive-phase convention: the order-three and order-six phases have irrational imaginary part. On the quartet's opposite-duad face, the four arrows between the duads break \(4:0,3:1,2:2,1:3,0:4\). Read the two inter-duad directions as the two relay outcomes (with marked duad order). The earlier four-class criterion is precisely the \(3:1\) or \(1:3\) case. Thus the selectors that visit all four tournament classes are exactly those with coherent projective order six or three in this *assigned* read. The neutral \(2:2\) read conflates the stripe and checkerboard, which hit two classes and one class respectively. This identifies the scope of the numerical bridge, including its failure to encode the full quartet.

## 3. Where a braid is possible

See [Etingof–Gelaki–Nikshych–Ostrik, Chapter 8](https://math.mit.edu/~etingof/egnobookfinal.pdf) for the categorical axioms and [Kassel–Turaev](https://web.math.ucsb.edu/~bigelow/books/kasselturaev.pdf) for Artin braid groups. A genuine braiding is invertible. A neutral *count* relay has rank one on its two-sheet fiber, so cannot be the crossing. The coherent lift is invertible but is not automatically a braiding either.

Write \(P=P_{12}\), \(Q=P_{23}\) on three tensor factors with at least two available colors. They satisfy \(PQP=QPQ\), \(P^2=Q^2=I\), \(P\ne Q\). Taking the same \(A I+B P_i\) at all crossings gives the braid defect \(A^2B(P-Q)\). Thus in this constant two-term ansatz only pure straight or pure crossed survives. For the spectral-parameter version put \(R_i(t)=(I+itP_i)/\sqrt{1+t^2}\) for real \(t\). Expansion gives
\[
R_1(x)R_2(x+y)R_1(y)=R_2(y)R_1(x+y)R_2(x).
\]
The linear swap coefficient demands the middle spectral difference be the sum of the outer differences; the other coefficients match, using the ordinary permutation braid relation. This gives coherent interchanges on three tagged lines whose pairwise parameters are differences of their addresses. It asserts the parameter-dependent Yang–Baxter move, not a braiding obtained from identical unmarked relays.

There is another boundary: if a *positive* crossing of address labels (a,b) always uses the ordered difference (a-b), a second positive crossing sees (b-a), so the two operators cancel. Together with the three-line relation this factors the colored transport through permutations; it is a symmetric interchange convention, not a detector of genuine positive full twists. An independent over/under or winding record is necessary. It is legitimate to use one fixed nontrivial (U) for the single generator of (B_2) as below, where there is no three-strand relation, but that one-generator example does not extend to identical crossings on three strands.

There is a sharp obstruction to forgetting phase *during* that move. Replace each crossing independently by \(M_i(t)=(I+t^2P_i)/(1+t^2)\). Then left minus right is
\[
-\frac{2xy}{(1+x^2)(1+(x+y)^2)(1+y^2)}(P-Q).
\]
The count version needs middle odds \(x^2+y^2\); coherent legality prescribes \((x+y)^2\). Both rules agree exactly when one outer parameter vanishes. At \(x=y=1\), two neutral outer relays give defect \(-(P-Q)/10\). This is a relational square term: the missing number \(2xy\) is itself the mixed leg in Euclid's formula with parameters \(x,y\). It is not a claim that every native tournament gluing implements this lifted gate.

## 4. Exactly what fourth powers can buy

For the neutral relay \(U^2=iP,\ U^4=-I,\ U^8=I\). Its quarter-turn return is exact **projectively** and its eighth-turn return is exact in this chosen matrix normalization. For nondegenerate rational triangles retaining only \(z^4\) identifies precisely the \(90^\circ\) rotational orbit. If the axes and reflection are forgotten as well, \(\Re z^4\) determines exactly the dihedral orbit on the unit circle: equal cosines imply \(4\phi'=\pm4\phi\bmod 2\pi\). The fourth harmonic is the lowest nonconstant rotationally invariant Fourier harmonic for this particular quarter-turn action. It is not a complete reading when the marked legs must be distinguished. Nor does four-step need mean all rational relays: the quartet's asymmetric \(3:1\) case has order six. This is different from sampling at fourth powers in the RH note, which uses analytic regularity to control information between samples; neither argument licenses truncating all higher phases.

For an ordinary two-strand braid the closure of \(\sigma_1^m\) is \(T(2,m)\), a knot when \(m\) is odd. The sheet permutation reads only \(m\bmod2\); the chosen neutral phase reads \(m\bmod4\) projectively, \(m\bmod8\) absolutely. Thus even the absolute normalization identifies \(\sigma_1^3\) and \(\sigma_1^{11}\), whose closures have determinants 3 and 11 (for odd positive \(m\), the Alexander polynomial is \((1+t^m)/(1+t)\) up to a unit; see [Ozsváth–Stipsicz–Szabó, Chapter 2](https://web.math.princeton.edu/~petero/GridHomologyBook.pdf)). Retaining the full exponent suffices for this two-strand family but pairwise exponent ledgers fail already on three strands: \([\sigma_1^2,\sigma_2^2]\) is pure and has all pairwise signed crossing sums zero. It is not trivial: under \(\sigma_1\mapsto\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)\), \(\sigma_2\mapsto\left(\begin{smallmatrix}1&0\\-1&1\end{smallmatrix}\right)\), which satisfy the braid relation, the commutator maps to \(\left(\begin{smallmatrix}13&8\\8&5\end{smallmatrix}\right)\). Thus the failure is about ordering, not insufficient precision on the pairwise sums.

There is a more fitting structural comparison: [Krammer's faithful representation](https://annals.math.princeton.edu/2002/155-1/p03) has \(\binom n2\) pair-indexed coordinates, the same index set as tournament arcs before fixing a spine. But its crossing acts by **mixing the pair coordinates** over a Laurent polynomial ring, not by keeping one scalar per arc. This suggests a precise test for further metagraph work: keep the marked bypass channels and ask whether their transfers verify the three-strand equation before collapsing to counts. The present noisy three-sign alphabet, or even a perfect pairwise winding ledger, cannot do that on its own.
