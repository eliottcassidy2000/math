# Why 105 doubles to 210: a marked Hamming switch and octonionic shell signs

2026-11-30. Merge of [the 105 mechanism atlas](../105_research_atlas_20261018f.md), [the labelled Hamming/matching bridge](../cardinality_bridges_20261018m.md), [Session 209 on the order-14 tournament stratum](../../../session209/numeric-14-15-27/PROOF.md), and [the fourth/eighth power shell formulas](../quaternion_octonion_power_shells_20261130/).

## 1. An eight-site object realizing both sides of 105 × 2 = 14 × 15

On eight labelled sites, let M be a perfect matching (four pairs). There are \(7!!=105\) such matchings. In binary coordinates write \(D_M\) for the dimension-three code of even unions of its pairs. It contains \(0\), six tetrads, and the all-ones word. A transversal selects one site from each pair. The sixteen transversals split into two \(D_M\)-cosets, by parity of the swaps from any reference transversal. Adjoining either coset to \(D_M\) gives a doubly-even self-dual [8,4,4] code \(C\), a labelled copy of the extended Hamming code. These are the two extensions sharing exactly \(D_M\). Indeed any additional word in a doubly-even extension must have an even dot product with every double pair; hence its pair parities are all equal. Zero pair parities keep it in \(D_M\); pair parities all one mean it is a transversal.

Conversely take a labelled Hamming code in its intrinsic affine model, evaluations of affine functions on \(\mathbb F_2^3\). The possible \(D_M\) inside it are exactly the dimension-three subcodes containing 1: the inverse images of planes in the dimension-three space of linear parts. Such a plane is the annihilator of a unique nonzero direction \(v\), and the corresponding \(M\) pairs points differing by \(v\). Equivalently the pairs are the repeated column addresses of \(D_M\). Thus each code meets seven matchings.

There are \(8!/|\operatorname{AGL}(3,2)|=30\) labelled Hamming codes. Their stabilizer consists of even permutations: any nonzero translation is four transpositions, and linear transvections (which generate the linear group) act by two transpositions. Relative to a reference labelling the thirty codes therefore fall into two canonical-up-to-exchange parity types of fifteen. Swapping one matched pair interchanges a panel's two codes and is odd. The pair of complementary Hamming codes, rather than an unlabelled sign, is the extra datum:

\[
210=105\cdot2=(15+15)\cdot 7=14\cdot15 .
\]

Both enumerations now count the **same** 210 flags \((M,C)\). There are 105 switches between opposite code types. The previous 105+30 classification of eight-label self-dual codes did not retain these edges. The replay constructs them exactly; the bipartite graph is connected, each vertex has degree seven and same-side distinct vertices have three common neighbours. We do not need to identify the design from those parameters alone.

## 2. Every switch carries a signed Ramanujan tau readout

Apply Construction A, \(L(C)=\{x/\sqrt2:x\in\mathbb Z^8,\ x\bmod2\in C\}\). For a fixed matching, change orthonormal coordinates independently on every pair by \((u,w)\mapsto((u+w)/\sqrt2,(u-w)/\sqrt2)\), where \(u,w\) are already in lattice units. The image of \(L(D_M)\) is \(D_8=\{y\in\mathbb Z^8:\sum y_i\text{ even}\}\). To check this, if the raw integers in a pair are \(a,b\), equal parity is exactly the condition that \((a+b)/2,(a-b)/2\) are integral. The sum of these coordinates over all pairs is the sum of the first raw entries, and is even precisely for an even number of odd pairs. Inverting the pair change gives the converse.

The union-of-pairs code (all pair unions, including odd ones) gives \(\mathbb Z^8\) as the third neighbour of this common index-two lattice. The two Hamming codes give the two spinor extensions \(E_+=D_8\cup\{k+\tfrac12\mathbf1:\sum k_i\text{ even}\}\) and \(E_-=D_8\cup\{k+\tfrac12\mathbf1:\sum k_i\text{ odd}\}\) of \(D_8\): opposite pair parities give half-integer coordinates, and swapping one pair reflects one output coordinate, exchanging the half-integer parity classes. Both are copies of \(E_8\), but the common coordinates retain their chirality.

Use the degree-eight harmonic probe \(P(y)=\prod_{i=1}^8 y_i\), or in the original paired coordinates \(2^{-4}\prod_{(i,j)\in M}(x_i^2-x_j^2)\) for signed pair orderings. With \(q=e^{2\pi i\tau}\) and \(\Theta_{L,P}=\sum_{y\in L}P(y)q^{|y|^2/2}\), we have
\[
\Theta_{E_+,P}=\tfrac12\Delta,\qquad
\Theta_{E_-,P}=-\tfrac12\Delta,\qquad
\Theta_{E_+,P}-\Theta_{E_-,P}=\Delta.
\]
The common even integer part vanishes by coordinate reflection; the odd integer coset also vanishes, so the third neighbour has zero weighted series. In the half part the signed difference is directly
\[
\left[\sum_{k\in\mathbb Z}(-1)^k(k+\tfrac12)q^{(k+1/2)^2/2}\right]^8
=\eta(\tau)^{24}=\Delta,
\]
using [Jacobi’s derivative identity](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1164.pdf); the two half moments are opposite under reflection. An independent proof uses weight 12 level one and the first shell: each weight is \(\pm1/256\), and the 128 half roots of each extension all have the indicated sign.

The sign can be kept consistently across the 105 switches. Fix a global orientation of the eight labels; order each pair internally so the resulting sequence of eight labels is even. Reordering pair blocks is even; changing two internal orders changes no sign in \(P\). Thus the polynomial is well-defined for each matching and the \(+\) and \(-\) codes are the two global parity types after choosing the reference. The sum over all 210 incidences with no sign mark is zero, while weighting by the code parity gives \(105\Delta\). This is an orientation-sensitive identity, not an equality of the unweighted theta series with \(\Delta\). It is also a third way to read the same \(\tau(n)\) beside the earlier planar \(120\Delta\) and intrinsic octonionic \(72\Delta\).

## 3. The same 105 in the scalar moment, and what 210 does to it

The eighth moment of a real standard Gaussian is \(7!!=105\): integration by parts recurses over the seven possible partners of the first slot, equivalently perfect matchings of the eight slots. For a uniform \(U\) on the unit 7-sphere, divide by the independent Gaussian radial moment to get
\[
\mathbb E U_1^8=\frac{105}{8\cdot 10\cdot12\cdot14}=\frac1{128}.
\]
Thus the same eight-slot matchings count the continuous moment against which the octonionic shell is measured. They are labelled abstract slots; the probabilistic formula by itself does not select a code sign.

Use \(T_8(t)=128t^8-256t^6+160t^4-32t^2+1\) and the 7-design lower moments \(1/8,3/80,1/64\) at degrees \(2,4,6\). For the unit-scaled octavian order at squared norm \(n\), with \(r_8(n)=240\sigma_3(n)\), the earlier ordinary eighth-power theorem gives the exact new scalar form
\[
 \sum_{N(x)=n}(\Re x)^8=\frac{n^4 r_8(n)}{128}+\frac9{16}\tau(n).
\]
The difference between the shell and spherical moment is thus the same coefficient that changes sign at the Hamming extension wall.

Now also use 105 and 210 as literal **shell norms**, not numbers of panels. For \(B(n)=\operatorname{Var}(\Re(x^4)/n^2)-41/100\) on that shell, the previous theorem gives \(B(n)=3\tau(n)/(20n^4\sigma_3(n))\). The [classical Hecke relations for \(\Delta\)](https://www.math.purdue.edu/~jlipman/MA598/Serre-Course%20in%20Arithmetic.pdf) show for every odd \(n\)
\[
 B(2^j n)=\frac{\tau(2^j)}{16^j\sigma_3(2^j)}B(n),\qquad
 B(2n)=-B(n)/6.
\]
This equality does not require division by \(B(n)\). The recurrence \(a_{j+2}=-24a_{j+1}-2048a_j\) for \(a_j=\tau(2^j)\) gives \(v_2(a_j)=3j\), by induction because the first term has smaller valuation; \(a_0=1,a_1=-24\). Thus no doubling step can create cancellation unless the odd base already cancels.

At 105, \(\tau(105)=252\cdot4830\cdot(-16744)=-20,380,127,040\); at 210, \(\tau(210)=489,123,048,960\). The variance corrections are respectively \(-6877/331852500\) and \(6877/1991115000\): opposite sides of the sphere variance, with the second exactly a sixth as far away. This is a genuine new reading of the old doubling identity, not evidence for universal nonvanishing at odd norms.

## 4. The other 105-to-210 transports

* In the [old cusp cube](../cusp105_cube_moore57_eight_sheet_20261130/), adding prime 2 adds one address bit. With cusp-order tensors \(K_N=\bigotimes_{p\mid N}\begin{pmatrix}p&1\\1&p\end{pmatrix}\), the two factorizations are literally the same 16-state operator:
  \(K_{210}\cong K_2\otimes K_{105}\cong K_{14}\otimes K_{15}\).
  The new Walsh eigenmultipliers are 3 and 1, and the all-minus eigenvalue stays 48. These factors describe cusp orders, not the variance multiplier above.
* At tournament order 14 the prior \(H=27\) census again gives 210 ordinary classes and 105 converse pairs. This supplies the same two-sheet count, not the Hamming switch graph. The tournament stratum has 28 degree-one nodes in its ambient quotient, while the two-colour Hamming switch graph is seven-regular. No map preserving those degree observations has been obtained.
* The old K6 matching/Richelot set has fifteen points in the count for a different reason: fix the partner of one point in an eight-site matching (seven choices) and match the remaining six sites (fifteen choices). This also gives \(105=7\cdot15\) on the same set of matchings; the Hamming parity type gives an additional factorization by incidence, not a canonical identification between six-site matchings and the fifteen Hamming codes of one parity.

Run `node replay.js`. It checks the full 210 incidences, the eightfold signed unary theta identity through norm 12, and the two shell corrections. No new tournament height-coverage, Lehmer, or Hecke-GRH claim is made.
