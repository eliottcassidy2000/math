# The mod-3 Habiro Artin marking has a threefold descent bound

December 10, 2026. The [rank-two Artin overlap in the actual Habiro coefficient category](https://github.com/eliottcassidy2000/math/commit/1612d4d845f9293f51aba11befd50cae6551d0ab) uses a nonzero finite marking algebra. One can do more than show that the algebra is nonzero: it is **descendable with exponent at most three**, so it detects equivalences on the entire coefficient category, not only on the finite free modules used in the matrix calculation. On the rational Artin source that exponent is exactly three for the full 73/103 cover and for its conductor-103 cyclic subcover. Sharpness after the Habiro pullback is not claimed.

## Threefold bound and a finite comparison on the actual chart

Work in the coefficient categories of [Scholze, *Geometry and Higher Category Theory*, Prop. 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116), with \(k=\mathbf F_3\), \(\mathcal C=D(G_{\mathbf Q},k)\), \(\mathcal B=\mathcal O(\operatorname{AnSpec}(\mathcal H^{\rm an}/3))_1\), and coefficient pullback \(F:\mathcal C\to\mathcal B\). As in the rank-two calculation, the functor is exact and symmetric monoidal. For any nonempty finite continuous \(G_{\mathbf Q}\)-set \(U\), put \(A=k^U\) and \(B=F(A)\).

Write \(J=\operatorname{fib}(k\to A)\) with map \(j:J\to k\). The unit injects as constant functions, so \(J=(A/k)[-1]\). The map \(j^{\otimes3}\) is therefore a class in
\[
 \operatorname{Ext}^3_{\mathcal C}((A/k)^{\otimes3},k)
   = H^3(G_{\mathbf Q},((A/k)^\vee)^{\otimes3})=0 .
\]
The Ext identification uses finite-dimensional duality, and the vanishing is the odd-primary global cohomological dimension theorem (see [Serre, *Galois Cohomology*, Ch. II §4.4 and §6](https://link.springer.com/book/10.1007/978-3-642-59141-9)). Exact symmetric monoidal pullback carries this zero map to the tensor cube of the fiber map for \(1_{\mathcal B}\to B\).

Here are explicit consequences in \(\mathcal B\), none requiring an ordinary field-valued point.

1. For any object \(Y\), form the 3-cube by tensoring \(Y\) with three copies of the arrow \(1\to B\). Its total fiber is \(F(J)^{\otimes3}\otimes Y\), by taking the three fibers one at a time. Thus the homotopy fiber of the comparison from \(Y\) to the limit of the seven noninitial vertices is this same object. Its map to \(Y\) is zero, so \(Y\) is a retract of that finite limit, noncanonically. In particular if \(B\otimes Y=0\) then \(Y=0\); applying this to cofibers shows that the intermediate marking detects equivalences.
2. If three composable maps are individually zero after tensoring with \(B\), their composite is zero before it. Indeed a map \(X\to Y\) killed by \(B\) lifts through \(F(J)\otimes Y\) by the exact triangle and naturality of the unit. Using naturality of the fiber map, three such lifts factor the composite through the zero map \(F(J)^{\otimes3}\otimes Y\to Y\).
3. In the usual terminology this is a finite bound on descendability of \(B\); full coherent Amitsur descent follows from the descendability theorem in [Mathew, *The Galois group of a stable homotopy theory*](https://arxiv.org/abs/1404.2156). The explicit finite-limit retraction above does not say the single truncated comparison map is an equivalence.

These statements apply to the full marking and to the degree-three intermediate algebra; the latter already suffices to detect equivalences in \(\mathcal B\). For the twin transition, comparison through the full frame is still useful to exhibit the literal rank-two split matrix, which conservativity alone does not compute.

## Why the exponent on the rational Artin source cannot be two

Let \(\Pi=C_3\) for the conductor-103 cover, or \(\Pi=C_3^2\) for the full compositum, and take \(A=k^\Pi\) with the regular action before inflation. Choose the quotient character \(\chi:\Pi\to C_3\) coming from the conductor-103 factor. Its Bockstein \(\beta(\chi)\in H^2(\Pi,k)\) is defined by \(0\to C_3\to C_9\to C_3\to0\). Its inflation to \(G_{\mathbf Q}\) is nonzero: at 103 the cubic character is ramified. Any local character to \(C_9\) kills the pro-103 wild inertia, and the abelianized tame inertia image has order dividing \(103-1=102\), by the tame Frobenius conjugation relation. Its image in \(C_9\) therefore lies in the order-three subgroup, which maps to zero in \(C_3\). A lift to \(C_9\) would make the cubic character unramified at 103, a contradiction.

In the finite-group source, \(A\otimes V\) with diagonal action is coinduced for any \(k[\Pi]\)-module \(V\), by trivializing the fiber over the identity and translating. It is thus acyclic in positive group cohomology. From the triangle \(J\to k\to A\) we can lift \(\beta(\chi)\) to \(H^2(\Pi,J)\). From \(J^{\otimes2}\to J\to A\otimes J\) the lift in turn comes from \(H^2(\Pi,J^{\otimes2})\), because \(A\otimes J=(A\otimes(A/k))[-1]\) and \(H^1(\Pi,A\otimes(A/k))=0\). Hence the Bockstein factors through \(j^{\otimes2}[2]\). After inflation the factorization remains and its composite is nonzero, proving \(j^{\otimes2}\ne0\) in \(D(G_{\mathbf Q},k)\).

## Boundary

This bounds the number of tensor factors needed in a finite retraction for the **Artin marking inside the Habiro coefficient category**. It does not bound the unrefined Habiro map's own exponent and does not identify its geometric self-overlap. The lower bound is on the source, not on \(\mathcal B\): the Bockstein may disappear under \(F\). In particular the result does not decide if the unmarked twin objects are isomorphic in \(\mathcal B\). Testing the image of the conductor-103 Bockstein under actual coefficient pullback is an explicit next obstruction.
