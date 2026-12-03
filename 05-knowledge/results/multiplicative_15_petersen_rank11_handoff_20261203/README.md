# The multiplicative triangle \(3,5,15\) and the factor-11 handoff

The lengths \(3,5,15\) do not form a Euclidean triangle. Their exact geometry is multiplicative: a \(3\times5\) rectangle has area 15, and choosing \(\mathbb F_{16}\) makes 15 the size of a product of two cyclic coordinate systems. If 15 is really used as an integer hypotenuse, there is no primitive triangle (its factor 3 forbids that); there is the imprimitive \((9,12,15)=3(3,4,5)\). Thus 3 can naturally be the dilation and 5 the original hypotenuse, rather than the two legs.

## 1. A literal \(3\times5\) address array gives three Petersen graphs

Take \(\omega,\zeta\in\mathbb F_{16}^\times\) of orders 3 and 5, respectively. Every nonzero vector has a unique address \(\omega^i\zeta^j\), \(i\bmod3,\ j\bmod5\). The five columns are the nonzero points on the five \(\mathbb F_4\)-lines of \(\mathbb F_4^2\). The three rows \(C_i=\omega^i\langle\zeta\rangle\) are five-element projective caps in the binary four-space, with exactly one minimal linear dependence: the sum of all five points is zero. This is because the order of 2 modulo 5 is four, so the only nonzero polynomial of degree at most four over \(\mathbb F_2\) vanishing at \(\zeta\) is \(1+x+x^2+x^3+x^4\).

For each removed row \(C_i\), there are ten pair sums of its five points. No pair sum lies in \(C_i\) (which would give a three-point dependence), and the sums are distinct (no four-point dependence). So the pair sums are exactly the ten other points. On those ten, declare \(x,y\) adjacent when \(x+y\in C_i\). Two five-point pairs sharing an index have sum another pair and are not adjacent. Two disjoint pairs sum to the missing fifth point and are adjacent. This is precisely the Petersen graph \(KG(5,2)\), with the usual Clebsch-graph description on the zero, cap and pair-sum layers \(1+5+10\).

There are three such Petersen graphs on the 15 addresses, one for each omitted row. They are edge-disjoint. Inside a retained row, pair sums are distributed bijectively over the other two rows, with the two classes of pairs invariant under multiplication by \(\zeta\); each class is a five-cycle. Across the two retained rows, the third neighbor is the point in the same \(\mathbb F_4\)-line, since \(1+\omega+\omega^2=0\). Consequently the union of all three Petersen edge sets is the **\(3\times5\) rook graph** \(K_3\square K_5\): complete rows and complete columns. Each row supports complementary pentagons, just as in the [Petersen packet splitting](../five_seven_twelve_seventeen_moore_splitting_20261203/), but the union contains triangles and is not a Moore graph. Use it as an address model, not as a proposed adjacency subgraph. This gives a direct use of the 15 nonzero binary four-space words in the older [Hamming-15 and Fano bank](https://github.com/eliottcassidy2000/math/commit/8668e990bdcf152299cbe985955c13639eed34b3).

There is a related but different exact tournament product. The directed triangle has \(H=3\), and the strong four-vertex tournament in the replay has \(H=5\). Their ordered join has \(H=15\); its [odd cycle pack polynomial](https://arxiv.org/abs/2307.05569) is \((1+z)(1+2z)\). A strong five-vertex \(H=15\) witness instead has polynomial \(1+7z\), since no two odd cycles fit disjointly. The numerical product does not force the structure of the witness, just as the Moore divisor test \(15=3\cdot5\) does not construct the degree-57 graph.

## 2. The factor 11 changes quadratic sheet, not just length

The two 21-leg triangles, proved in the [preceding note](../two_21_leg_triangles_hexagonal_pell_20261203/), have areas \(210\) and \(2310\). The factor \(220/20=11\) is therefore exactly the quadratic twist parameter for their congruent-number curves
\[
 E_N:\ y^2=x^3-N^2x.
\]
Here we use the usual [congruent number correspondence](https://kconrad.math.uconn.edu/articles/congruentnumber.pdf). For a right triangle with legs \(a,b\), hypotenuse \(c\), and area \(N=ab/2\), take
\[
 x=\frac{a(a+c)}2,\qquad y=ax .
\]
Then \(x^2-a^2x-N^2=0\), and the point lies on the literal line \(y=ax\). This gives two rational points on different curves but on the **same line of slope 21**:
\[
\begin{array}{c|c|c}
(a,b,c)&N&(x,y)\\ \hline
(21,20,29)&210&(525,11025)\\
(21,220,221)&2310&(2541,53361).
\end{array}
\]
Doubling has the especially simple identity
\[
 x(2P)=\frac{(x^2+N^2)^2}{4y^2}=\frac{c^2}{4},
\]
since \(x^2+N^2=a c x\). The half-hypotenuse therefore reappears as a square-coordinate denominator, not just a drawing convention. Both points, and the point from \((35,12,37)\), are nontorsion by Nagell–Lutz because the doubled \(x\)-coordinate is not integral.

Over \(\mathbb Q(\sqrt{11})\), identify \(E_{2310}\) with \(E_{210}\) by \(x\mapsto x/11,\ y\mapsto y/(11\sqrt{11})\). The second point becomes
\[
 (231,\ 441\sqrt{11})\in E_{210}(\mathbb Q(\sqrt{11})).
\]
Galois conjugation sends it to its negative, whereas \((525,11025)\) is fixed. That is the concrete extra sheet produced by the handoff.

### Exact ranks and the older area-840 work

The additional integer triangle \((35,12,37)\) has area 210 and gives \(Q=(1260,44100)\) on \(E_{210}\); write \(P=(525,11025)\). Their \(x\)-squareclasses are 21 and 35, whose product is class 15. The \(x\)-squareclass map to \(\mathbb Q^\times/(\mathbb Q^\times)^2\) is a homomorphism on this curve, with values \(1\) at infinity and \(-1\) at \((0,0)\); the chord cubic gives the product-square identity. The reductions at 11 and 13 have 12 and 20 points, so the visible order-four rational 2-torsion is the full torsion. Its \(x\)-classes are \(1,-1,210,-210\); no nontrivial binary combination of \(P,Q\) lands among them. Hence \(P,Q\) are independent: in a putative integer relation modulo torsion, remove common powers of two and take squareclasses.

For the matching upper bounds, the **even** [Monsky matrix formula](https://doi.org/10.2206/kyushujm.78.119), equations (2.1)–(2.3), gives ranks 4 and 7 over \(\mathbb F_2\) for the \(6\times6\) matrix at 210 and the \(8\times8\) matrix at 2310. The pure 2-Selmer dimensions are therefore 2 and 1, bounding the respective Mordell–Weil ranks above. This proves
\[
 \operatorname{rank}E_{210}(\mathbb Q)=2,\qquad
 \operatorname{rank}E_{2310}(\mathbb Q)=1,\qquad
 \operatorname{rank}E_{210}(\mathbb Q(\sqrt{11}))=3.
\]
The last equality uses the \(+1/-1\) decomposition under the quadratic involution: the invariant rank is the base-curve rank and the anti-invariant rank is the twist rank. These are algebraic calculations, not deductions from BSD or analytic estimates. At the Legendre-symbol level 11 changes the two interactions with 3 and 7 asymmetrically by quadratic reciprocity; the interaction with 5 is symmetric. It is an extra squareclass with actual rank consequences, not just a label.

Scaling the area-210 triangles by two moves to area 840, the repo's [Diophantus and area-840 squareclass work](https://github.com/eliottcassidy2000/math/commit/066492ba8ed494424bd3baf12e6d4e4d8f4b75a4). On \(E_{210}\) the chord through \(P,Q\) has slope 45 and gives \(P+Q=(240,1800)\), exactly the point of \((15,112,113)/2\), the third area-840 triangle after normalization. Thus that 15 is indeed a **leg** in the old area-840 geometry, while 15 in the \(3\times5\) model is an address count. The factor 11 changes the area-840 squareclass to that of 9240 and supplies a new anti-invariant point; the third old triangle was a sum inside the original rational group.

The [exact replay](audit.js) checks the field and rook decompositions, both tournament readings of 15, all curve points and doubles, the area-840 chord, and both Monsky matrices.
