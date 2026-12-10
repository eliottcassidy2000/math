# Odd-prime Witt carries hide the first projective inertia relation

2026-12-10 · ramanujan. **PROVED.** This extends the [binary Witt-lift mechanism](heraclitus_witt_projective_three_mark_inertia_20261210.md) to odd primes. The ternary exceptional ratios are classified exactly. The four-cut count below is for cuts containing a collinear triple, not for every four-cut.

Let \(q=p^m\), \(m\ge3\), and mark all \((q-1)/(p-1)\) points of \(\mathbb P_{\mathbb F_p}(\mathbb F_q)\). For each projective point choose a Teichmüller representative as a column in the length-two Witt ring \(W_2(\mathbb F_q)\), viewed as a free rank-\(m\) module over \(\mathbb Z/p^2\). Define the integral carry polynomial
\[
                  C_p(X,Y)=\frac{X^p+Y^p-(X+Y)^p}{p}.
\]
For a collinear triple, use residue representatives \(x,y,x+y\), with \(x,y\) independent over \(\mathbb F_p\), and put \(t=y/x\). Its three-column Smith form has two unit pivots and one pivot of valuation exactly one if and only if
\[
                C_p(1,t)\notin\langle1,t^p\rangle_{\mathbb F_p}.
\]
Thus **every collinear triple has valuation-one carry** if every prime divisor of \(m\) is greater than \(p\). For \(p=3\), the exact condition on \(m\) is \(\gcd(m,6)=1\).

## Two kinds of subfield exceptions

The first Witt identity gives
\[
             [x]+[y]-[x+y]=p[\kappa]\pmod {p^2},
                  \qquad \kappa^p=C_p(x,y).
\]
This follows from the second Witt polynomial \(X_0^p+pX_1\) and the fact that multiplication by \(p\) puts the Frobenius of the first digit in the second Witt coordinate. Scaling columns by the Teichmüller lifts of nonzero \(\mathbb F_p\)-coefficients is a unit operation over \(\mathbb Z/p^2\), so the normalization \(x,y,x+y\) does not alter the test. Eliminating the first two unit pivots leaves the projection of \(p[\kappa]\) to the quotient by their span. By homogeneity, \(\kappa/x\) is outside \(\langle1,t\rangle_{\mathbb F_p}\) precisely when the displayed criterion holds.

An exceptional \(t\notin\mathbb F_p\) satisfies \(C_p(1,t)=A+B t^p\) for some \(A,B\in\mathbb F_p\). The leading term of \(C_p(1,T)\) has degree \(p-1\) and coefficient \(-1\), so no one of these equations is the zero polynomial, and their degrees are at most \(p\). The minimal polynomial degree of \(t\) must consequently be between 2 and \(p\) and divide \(m\). This proves the sufficient condition without requiring a genericity hypothesis for individual triples.

For \(p=3\), the criterion reduces to \(t+t^2\in\langle1,t^3\rangle_{\mathbb F_3}\). If \(2\mid m\), all six ratios in \(\mathbb F_9\setminus\mathbb F_3\) are exceptional simply because the span is then the whole quadratic subfield. The only cubic polynomials without an \(\mathbb F_3\)-root among \(B T^3+T^2+T+A\), \(A\in\mathbb F_3,\ B\ne0\), are
\[
                   T^3+T^2+T+2,\qquad 2T^3+T^2+T+1 .
\]
Checking their values at \(0,1,2\) proves this assertion. Their six roots form the other exceptional ratios, present iff \(3\mid m\). Quadratic and cubic ratios are disjoint, and there are no further exceptions. The [finite-field replay](../../04-computation/experiments/odd_witt_projective_carry_20261210.js) independently counts six, six and zero exceptional ratios for \(q=9,27,243\).

## The four-cut witness and its exact line-based count

Assume all collinear triples have valuation-one carry. For a fixed triple, the carry \(\kappa\) spans, together with its two residue directions, a three-dimensional space \(W=\langle x,y,\kappa\rangle_{\mathbb F_p}\). A fourth projective point outside the triple's line makes a four-column set of residue rank three. It has a **primitive** relation modulo \(p^2\) if and only if the fourth point lies in \(W\). Indeed its only relation modulo \(p\) comes from the original triple. Lifting that relation is equivalent to absorbing its first carry in the span of the four residues; scaling the relation by a nonzero coefficient does not change this span test. There are exactly \(p^2\) such points, since \(W\) has \(p^2+p+1\) projective points and the line has \(p+1\). The collinear triple in each resulting cut is unique. Thus the number of these particular four-cuts is exactly
\[
           p^2\binom{p+1}{3}
                  \frac{(q-1)(q-p)}{(p^2-1)(p^2-p)}.
\]
The fraction counts the residue lines by ordered independent bases. For \(p=3,m=5\) this gives \(43{,}560\) line-based detectors. Possible four-cuts with no collinear triple are not counted by this formula.

## Arithmetic realization at higher precision

Fix \(R=\mathbb Z/p^e\), \(e\ge2\), and choose any one of the successful four-cut witnesses. Lift the Teichmüller columns arbitrarily from precision two to precision \(e\). Make the chosen primitive four-column relation exact by correcting one of its columns whose relation coefficient is a unit: the correction is divisible by \(p^2\) and does not change any prior carry test. Let \(H:R^n\to R^m\) be this full projective column map, \(n=(q-1)/(p-1)\). It has a unit minor from a residue basis, hence its kernel is free of rank \(n-m\). Choose \(B_0:R^n\to R^{n-m}\) identifying that kernel and append \(n-m\) common outside basis columns in the bottom coordinates. Compare the matrices with projective block \((H;0)\) and \((H;p^a B_0)\), \(1\le a<e\).

A three-mark collection with no projective line relation is already independent mod \(p\), including collections with outside basis columns. A collinear projective triple has Smith pivots \(1,1,p\) and kernel killed by \(p\); its kernel is thus killed by the added bottom map. So all at-most-three-mark quotient degrees agree. The chosen four-cut has a free primitive kernel direction, detected with image order \(p^{e-a}\) by the added bottom map. Killing the whole projective block gives \(C_{p^e}^{\,n-m}\) versus \(C_{p^a}^{\,n-m}\), while the original full groups agree. Use independent cyclic degree-\(p^e\) factors at rational primes \(1\bmod 2p^e\) to realize both matrices on the same tame marks. This is not a classification of carry-free projective boards at arbitrary odd field degree.

Witt coordinate conventions: [Hazewinkel, Witt vectors](https://people.math.rochester.edu/faculty/doug/otherpapers/Hazewinkel-Witt.pdf). The geometric distinction is between the subfield degree controlling a first carry and the line span that can absorb it when one more mark is present.
