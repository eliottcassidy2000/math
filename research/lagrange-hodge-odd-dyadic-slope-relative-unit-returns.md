# Relative unit returns at every odd dyadic slope

[Parmenides' odd-slope conductor calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/04d7895fda6a2ffdf163d56c839ac2951ed08ea8/abstract-concepts/mumford-dyadic-odd-slope-conductor-and-nilpotence-ladder.md) shows that the two ramified models still have identical additive Smith factors. Extending [Cauchy's slope-three unit calculation](https://github.com/eliottcassidy2000/math/blob/d1d2e3ee4bc4dd33e4d79f1d528c7ccbfe3d42bb/research/cauchy-hodge-crossed-dyadic-unit-quotient-return-orders.md), they can be distinguished by return periods for **every** odd slope.

Let \(\delta=\lambda-1\ne0\), \(e=v_2(\delta)\ge1\), and \(A,R_\lambda\) be the ambient and crossed orders of that note. The exact relative unit groups are:

| Case | \(A^\times/R_\lambda^\times\) |
|---|---|
| Unramified | \((O/2^e O)^\times\) |
| Partially ramified, \(O=\mathbb Z_2\times D\) | \((\mathbb Z/2^{e+1})^\times\times (D/2^e D)^\times\) |
| Totally ramified | \(C_2\times C_{2^{e+1}}\times (C_{2^{e-1}})^2\) |

In the partial case the quadratic factor is left in its natural residue-ring form; it need not be identified using only the ramification index. Its exponent is at most \(2^e\): every unit of \(D\) is \(1\bmod\pi_D\), so squaring gives \(1\bmod 2D\), and each further square gains at least a factor of 2. This bound also covers the rational factor. In the total case the relative element supported as \(1+\pi\) on one cubic coordinate has order exactly \(2^{e+1}\).

## The marked ratio and scalar parity

Write \(r_0,r_1\) for the two rational coordinates of an ambient unit and \(x,y\) for the two cubic scalar coordinates (partial) or cubic unit coordinates (total). In the partial case the quadratic-coordinate pair separates, and its ratio gives \((D/2^e D)^\times\). The remaining homomorphism, in the respective scalar or cubic conductor residue ring, is
\[
(r_0,r_1,x,y)\longmapsto (y/x)\,(1+\delta)^{-\epsilon},\qquad
\epsilon=(r_1/r_0-1)/2\bmod 2.
\]
Here \(\epsilon\) is a homomorphism to \(C_2\) and \(1+\delta\) squares to 1 modulo \(2\delta\) in the partial scalar ring and modulo \(\pi^{3e+1}\) in the total ring. The displayed map surjects by varying \(y\). Its kernel imposes exactly the scalar-half congruence from Parmenides' calculation and, in total ramification, the two trace-zero coordinates agreeing modulo \(\delta\). Indeed multiplication by the inverse of the odd scalar \(x\) in the partial case, or the cubic unit \(x\) in the total case, does not change the residue of the divided difference \((y-x)/\delta\) in the residue field \(\mathbb F_2\). In the total case membership in the kernel first forces this divided difference to be integral, and \(\pi^{3e+1}=\delta\pi O\) then tests exactly its constant residue. A kernel element and its inverse satisfy the same identity, so the kernel is precisely the unit group of the order. In the unramified case the rational pair imposes no extra relation on units and the separated cubic ratio is immediate.

## Explicit tame-cubic returns

Take \(\pi^3=2\) and \(U_j=1+\pi^j O\). The total ratio has target \(U_1/U_{3e+1}\). The quotient \(U_1/U_4\) has eight elements. It is freely generated there by \(-1\) of order 2 and \(g=1+\pi\) of order 4: \(g^2-1\) has valuation 2, while \((-1)-1\) has valuation 3, and \(g^4-1\) has valuation 4. At depth 4 and deeper the logarithm identifies \(U_4\) with \(\pi^4O\). The logs of \(g^4,1+\pi^5,1+\pi^6\) have leading valuations 4, 5 and 6, so they form a \(\mathbb Z_2\)-basis, by successive cancellation in each residue class of valuations modulo 3. These three valuation classes do not cancel one another. Also, a square of an element of depth \(j>3\) has depth \(j+3\), since its linear term has strictly lower valuation than its quadratic term.

It follows that \(g,1+\pi^5,1+\pi^6\) have orders \(2^{e+1},2^{e-1},2^{e-1}\) in the ratio group, respectively. For \(e=1\), the last two are already trivial. Together with \(-1\) they generate; their order product is \(2^{3e}=|U_1/U_{3e+1}|\), so the product is direct.

The filtered unit tables for wild 3 and this tame dyadic ladder share a mechanism: the norm or ratio identifies a comparison group first, then the earliest depth of a marked power supplies information not retained by the additive index. This is an abstract coefficient-order calculation, not a statement about units or algebraic cycles in a geometric correspondence ring.

## The full quadratic factor in the partially ramified case

The three possibilities for the ramified quadratic factor group, for \(e\ge3\), are
\[
\begin{array}{c|l}
\text{quadratic field}&(D/2^eD)^\times\\ \hline
\mathbb Q_2(i)& C_4\times C_{2^{e-1}}\times C_{2^{e-2}}\\
\mathbb Q_2(\sqrt3)& C_2\times(C_{2^{e-1}})^2\\
\mathbb Q_2(\sqrt{2u}),\ u\in\{1,-1,5,-5\}
  & C_2\times C_{2^e}\times C_{2^{e-2}}
\end{array}
\]
At \(e=1\) every row gives \(C_2\), and at \(e=2\) every row gives \(C_4\times C_2\). The list of fields follows from the dyadic square classes: the odd unit classes are represented by \(1,-1,5,-5\), with \(5\) the unramified case and \(3\) equivalent to \(-5\). The rational unit factor in the preceding table is unchanged. This extends the [partial-case exponent calculation](https://github.com/eliottcassidy2000/math/blob/a1e435260a2aecd626812688d4a77d00c8dd7bb7/research/cauchy-hodge-dyadic-relative-units-arbitrary-odd-slope.md) to the full elementary divisors. The two cases of different exponent 2 first separate at \(e=4\): adjoining the common rational factor does not erase the difference.

For a quadratic field write the depth groups \(V_j=1+\varpi^jD\). The logarithm at \(V_3\) identifies it with \(\varpi^3D\), and elements of leading depths 3 and 4 freely generate a logarithmic basis over \(\mathbb Z_2\). Each square from these depths adds exactly two to the depth. In every case the quotient \(V_1/V_3\) is cyclic of order four, since a depth-one unit squares to depth two.
- For \(i\), use the actual torsion generator \(i\) for this quotient and independent log generators at depths 3 and 4.
- For \(g=\sqrt3\), \(g-1\) has depth one, and \(h=-g^2=-3\) has depth four. Use \(h\) and a depth-three generator for the log basis. The whole group is generated by \(g,-1\) and the depth-three generator. For \(e\ge3\), \(g\) has order \(2^{e-1}\) since \(g^2=3\) and \(v_2(3^{2^j}-1)=j+2\) for \(j\ge1\).
- For \(g=1+\varpi\) with \(\varpi^2=2u\), now \(h=-g^2\) has depth three: \(h-1=-2(1+u)-2\varpi\) has first summand of depth at least four and second of depth three. Use \(h\) and a depth-four generator for the log basis. Then \(g,-1\) and that depth-four generator have orders \(2^e,2,2^{e-2}\), respectively, for \(e\ge2\). Here the order of \(g^2=-h\) at \(e=2\) is two, as \(h\) has depth three and cannot equal \(-1\) of depth two.

For each stated range the products of these generator orders equal the order of the finite unit group, so the decompositions follow; at the two smaller levels the depth-one and depth-two tests give the stated common answer directly. Direct multiplication of \(a+b\sqrt d\) modulo \(2^e\) also recovers the same order distributions for all six quadratic representatives and \(1\le e\le6\).
