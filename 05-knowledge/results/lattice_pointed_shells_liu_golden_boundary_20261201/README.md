# Identical lattice shell counts with different designs, and Liu's golden-ratio boundary

Both supplied counterexamples hold for the original published statements. They also suggest two extensions: a weight-enumerator criterion that builds equal-theta lattices with different shell designs, and an exact limiting classification of the flat-triangle obstruction.

## 1. What 8, 144 and 512 count

[Coulangeon–Lazzarini, Conjecture 21](https://arxiv.org/pdf/1401.2891#page=21) requires the first two nonempty shells of a lattice to be spherical 2-designs and predicts the same for every shell. [Cinna Davis's counterexample](https://itsdavis.com/solved-conjectures/results/coulangeon-lazzarini-two-shells/proof/) takes \(2\mathbb Z^{10}\) together with its coset with parity word \(0111111111\). Coordinate sign changes make first moments and cross-coordinate second moments zero. The first three squared norms and the remaining diagonal second moments are

| Squared norm | Shell size | Second-moment diagonal |
|---:|---:|---|
| 4 | 20 | 8 in every coordinate |
| 8 | 180 | 144 in every coordinate |
| 9 | 512 | 0 in the first coordinate, 512 in each of the other nine |

At norm 4 each coordinate has two signs of an entry of magnitude 2. At norm 8 each coordinate chooses one of nine partners and four sign combinations, each contributing 4. At norm 9 the nonzero coset takes all sign choices on nine unit entries and cannot touch the first coordinate. The diagonal rows are **unnormalized moments**, not numbers of vectors per coordinate. Equal moments for the first two rows and unequal moments for the third give exactly the asserted disproof.

## 2. A weightwise criterion, and a split invisible to the whole theta series

Let \(C\subseteq\mathbb F_2^n\) be any binary linear code and \(L_C=\{v\in\mathbb Z^n:v\bmod2\in C\}\). Write \(A_i(w)\) for the number of weight-\(w\) codewords using coordinate \(i\). Then:

> The first non-design squared norm of \(L_C\) is precisely the least weight \(w\) for which some \(A_i(w)\neq A_j(w)\). If no such weight exists, every nonempty shell is a 2-design.

For the proof, write \(E,O\) for the squared-norm series of even and odd integers, and \(E_2,O_2\) for the corresponding series with each term weighted by the coordinate square. Within a codeword of weight \(w\), a used coordinate contributes \(O_2O^{w-1}E^{n-w}\) and an unused one contributes \(E_2O^wE^{n-w-1}\). Thus the difference of coordinate-square series is
\[
 (EO_2-OE_2)\sum_{w=1}^{n-1}(A_i(w)-A_j(w))O^{w-1}E^{n-w-1}.
\]
The end weights have no imbalance. The term indexed by \(w\) starts at \(q^w\) with coefficient \(2^w(A_i(w)-A_j(w))\), since \(E=1+\cdots,\ O=2q+\cdots,\ O_2=2q+\cdots,\ E_2=O(q^4)\). Hence later weights cannot cancel the first imbalance. Coordinate sign changes handle all other entries of the moment matrix, proving the criterion. In contrast, the **ordinary** theta series is \(\sum_w A(w)E^{n-w}O^w\), and sees only the unpointed weight counts \(A(w)\).

**An equal-theta pair.** Number the eight possible binary generator columns of height three by \(0,\dots,7\). Use the following multiplicity vectors, in that order:
\[
 B=(0,0,2,2,2,2,2,2),\qquad C=(0,1,1,2,1,2,2,3).
\]
Both dimension-three codes have enumerator \(1+4z^6+3z^8\). In \(B\), each present column type is used by exactly two weight-6 words and two weight-8 words. In \(C\), the numbers at weight 6, for types 1 through 7, are \((3,3,2,3,2,2,1)\). This is verified by the eight linear functionals on \(\mathbb F_2^3\). Thus the first lattice is all-shell isotropic and the second first fails at norm squared 6, even though **their ordinary theta series agree at every norm**.

Repeat every coordinate \(t\) times for any positive integer \(t\), replacing the polynomial by \(1+4z^{6t}+3z^{8t}\) for both codes. The first imbalance now occurs at norm squared \(6t\) while all ordinary shell counts still agree. Below that value the common shells are exactly the attainable positive multiples of 4, giving \(\lfloor(6t-1)/4\rfloor\) initial design shells in both; the multiples in that interval are attained using independent magnitude-2 coordinates. For odd \(t\) the first defect shell contains only nonzero parity cosets. Both lattices are orthogonally indecomposable: the shortest vectors are the coordinate axes \(\pm2e_i\) up to magnitude, so any orthogonal split forces a coordinate split and the binary code to be closed under restriction to each side. The nonzero words have pairwise overlapping supports (two disjoint ones would have weight sum at least \(12t\), whereas there is no such word); their union uses every coordinate. Therefore no such split exists. This strengthens the delay example by holding the entire unpointed theta observable fixed, not by asserting minimal dimension. It parallels the [area-840 equal-edge phenomenon](../area840_all_genera_and_squareclass_ranks_20261201/README.md): the missing datum here is the distribution of support across coordinates.

## 3. Liu's counterexample and the exact flat boundary

[Liu's Conjecture 1, equation (68)](https://files.ele-math.com/articles/jmi-14-11.pdf#page=12) explicitly allows an interior point of **any** triangle, despite the paper title. For the coordinates in [Ali Romman's repository](https://github.com/aliromman/math/blob/main/conjectures/LiuMedianRatio/README.md), the replay encloses the two sides in the disjoint rational intervals \((45.735,45.736)\) and \((45.951,45.952)\). The point is strictly on the altitude segment below \(C\), and \(C\) is obtuse because the vectors from \(C\) to \(A,B\) have negative dot product. This refutes the printed statement, not the classical Erdős–Mordell inequality or an acute-only variant.

Normalize the base to length one and put \(A=(0,0),B=(1,0),C=(u,h)\), using reflection so \(0<u\le1/2\). As \(h\downarrow0\), the conjectured right side, multiplied by \(h\), tends to
\[
 F(u)=\frac{u(1-u)(2-u)}{1-u+u^2}.
\]
Indeed \(R=ab/(2h)\), the limiting median sum is \(2-u\), and the limiting squared-side sum is \(2(1-u+u^2)\). On the altitude at \(P=(u,th)\), with \(0<t<1\), the scaled left side tends to \(1/(2-t)\). Thus any \(u\) with \(F(u)>1/2\) yields an entire open family of strict interior counterexamples at sufficiently small height. The exact factorization is
\[
 F(u)-\tfrac12
   =\frac{(2u-1)(u^2-3u+1)}{2(1-u+u^2)}.
\]
So the foot coordinates with a strictly negative limiting gap are precisely
\[
 \phi^{-2}<u<\tfrac12,\qquad 0<t<2-1/F(u)
\]
on this altitude chart (and reflections). The disproof point uses \(u=4/9,\ t=1/100\), comfortably inside this interval. Here \(\phi^{-2}=(3-\sqrt5)/2\) is literally the same quadratic irrational as in the [Zeckendorf carry](../area840_zeckendorf_operation_strands_20261201/README.md), now arising from the sign of a limit, not from Fibonacci dynamics.

**Even after optimizing over all interior points, the same footprint is exact for strict limiting failure.** For \(P=(x,th)\) its normalized barycentric coordinates are \(\lambda_C=t,\lambda_B=x-ut,\lambda_A=1-x-(1-u)t\). The scaled left side tends uniformly on the closed barycentric simplex to
\[
 \frac{1+|x-u|}{(1-x)/(1-u)+x/u-t}.
\]
The denominator formula comes from the three distances being \(\lambda_A h/a,\lambda_B h/b,\lambda_C h\), and it is uniformly bounded away from zero for fixed \(u\). At fixed \(x\) the limiting ratio is minimized by \(t=0\). On either side of \(x=u\) it is a ratio of affine functions, so its minimum is among \(x=0,u,1\). These give \(1-u^2,1/2,u(2-u)\); the optimum is therefore \(\min(1/2,u(2-u))\), approachable by interior points. When \(u(2-u)<1/2\), one has \(F(u)/[u(2-u)]=(1-u)/(1-u+u^2)<1\), so that endpoint does not create additional strict limiting failures. This leaves precisely the golden-ratio interval, with its reflected counterpart. Equality of leading coefficients at the boundaries is not a finite-height assertion.

Within these flat limits the worst relative ratio of actual optimum to proposed bound is about \(0.980269\). It occurs at the unique maximizer of \(F\) on the violating interval, near \(u=0.440459\). The derivative numerator is \(u^4-2u^3+4u^2-6u+2\), strictly decreasing on \([0,1/2]\), with a root in the interval. This is an optimum of the flat limit only, not of all triangles.

Run `node verify.js` to reproduce the diagonal moments, equal-theta code profiles, and rigorous interval check of the supplied coordinates.
