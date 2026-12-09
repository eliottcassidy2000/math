# Closing the bridge word changes its exact linear rank

For two anchors and \(d\) other colors, let \(f(w)\) be the signed full-mask bridge charge of the **closed** word \(w\), with each occurrence counted, and put \(m=2^d\). The cyclic concatenation matrix \(H_{u,v}=f(uv)\), indexed by all finite words, has rank
\[
 \operatorname{rank}H=6m-4
\]
over every field. In particular the rank in the four-ending example is 20, as opposed to [Kaczynski's rank 10 for the open charge](https://github.com/eliottcassidy2000/math/commit/1678b87fcdfd924650e5edd74f0776a7e20302c2). The rank here is also not the [number of boundary profiles](slack_seminar_boolean_bridge_gluing_20261209.md). These are three separate budgets.

## Anchored rows

An anchored segment gives first and last endpoint states \(R,L\), each consisting of an anchor type and exterior mask, and internal signed charge \(t\). Regard \(R,L\) as basis vectors in a space of dimension \(2m\). Between facing endpoints the bilinear form \(B\) has matrix \(J\otimes K\), where \(J\) gives the antisymmetric two-anchor sign and \(K_{U,V}=\mathbf1\{U\cup V=E\}\) is the invertible full-mask matrix. \(B\) is nondegenerate alternating, even in characteristic 2. Take the baseline \(e=(a,E)\), and write \(x=L-e,y=R-e\) in the sum-zero hyperplane \(W\). Let \(\tau=t+B(x,e)+B(e,y)\). For two anchored words the closed charge is
\[
 \tau+\tau'+B(x,y')+B(x',y).
\]
The evaluation features \((1,\tau,x,y)\) span the full direct sum: realize every ordered state pair by an actual segment, and at a fixed state pair insert an interior unit-charge cycle to change \(t\) by one. The restriction of \(B\) to \(W\) has a one-dimensional radical (the nonzero inverse image of the defining linear functional for \(W\), itself in \(W\) by alternation). The anchored block therefore has rank \(2+2(2m-2)=4m-2\).

## Anchorless rows and the closing correction

An anchorless word contributes only its color mask \(C\); the row against an anchored segment is
\[
 t+s(L,R)\,\mathbf1\{\operatorname{mask}(L)\cup\operatorname{mask}(R)\cup C=E\},
\]
where \(s(L,R)=+1,-1,0\) depends on the anchor labels. For \(C=E\), this row is exactly the anchored baseline \(L=R=e,t=0\): it is \(\tau\) against an anchored segment and zero against anchorless segments. Thus it adds no dimension.

Subtract it from each of the \(m-1\) other anchorless rows. These differences are independent modulo even the full space of anchored features. Indeed, they are functions of the form \(s(L,R)g(U\cup V)\) and vanish when \(U\cup V=E\). If any such combination is additive in the first and last states (it cannot depend on \(t\)), its identically zero values on equal-anchor states force the separate state functions to be constant for each anchor type. On opposite-anchor states it is then independent of \(U,V\), and must vanish by taking \(U\cup V=E\). Invertibility of \(K\) implies all coefficients were zero.

Adjoining a symmetric row/column block whose \(m-1\) columns are independent modulo the existing column space adds \(2(m-1)\) to the rank. To see this, pivot off the nondegenerate part of the old symmetric form; each independent new column pairs with one previously radical direction, giving an invertible block of twice the new dimension regardless of the new–new entries. The result is \(4m-2+2(m-1)=6m-4\). Finite controls using all anchored endpoint pairs, one extra unit-charge representative, and all anchorless masks give ranks \(8,20,44,92\) for \(d=1,2,3,4\), respectively.

[Euler independently obtained the same formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796856842598119?thread_ts=1796855245.499679) by Boolean inversion and a six-feature decomposition for every nonempty missing-color set. This note gives the complementary proof by anchored radicals and anchorless row extension. Since the exhibited finite profile matrix has the same rank over every prime field as over the rationals, all its nonzero integer Smith factors are 1. Thus the cyclic bridge pairing has a saturated integral image on that profile matrix, not just a rank formula over characteristic zero.
