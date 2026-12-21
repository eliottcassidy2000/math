# Flat Moore pentagons force a residual spectral fingerprint

Combine the [five-column shell](euler-moore-pentagon-shell-five-column-transport.md) with the [triangle-square holonomy criterion](moore-pentagon-flatness-triangle-holonomy-square.md). If a degree-57 Moore graph has even **one** flat pentagon, deleting that pentagon and its 275 immediate external neighbors leaves a 2,970-vertex 52-regular graph with adjacency spectrum
```
52^1, 7^1454, (-8)^1245, (-3)^54,
((sqrt(5)-1)/2)^108, ((-sqrt(5)-1)/2)^108 .
```
In particular it is connected. This is a conditional spectral test for a marked construction, not a degree-57 existence result.

Write q=k−2. The boundary B has five columns of q vertices. Under flatness choose a common sheet label so that its induced adjacency is A_B=A(C5)⊗I_q, numbering the five columns in boundary-cycle order. Let N be its incidence to the remaining vertices R, and D the induced adjacency of R. A vertex of B has q−1 neighbors in R. The five-column hole lemma gives zero common R-neighbors for two distinct vertices of the same column, and across columns it gives one except for equal sheets. Hence
```
NN^T=(q−1)I+(J5−I5)⊗(Jq−Iq).
```
The four tensor subspaces (constant or sum-zero on each leg) have eigenvalues 5(q−1), 0, q−5 and q, in the order constant/constant, sum-zero/constant, constant/sum-zero, and sum-zero/sum-zero. This is the exact marked overlap, not just the aggregate Gram trace.

The Moore identity A²+A−(k−1)I=J, in the B×R block, becomes A_B N+N D+N=J. On the nonconstant part of the image of N^T, D acts by transporting −I−A_B. For q=55 the constant/sum-zero component contributes eigenvalue −3 of multiplicity 54; the two nontrivial pentagon frequencies contribute the two numbers (−1±√5)/2, each of multiplicity 108. The constant component contributes 52 once, since R is 52-regular. The R×R block gives D²+D+N^TN−(k−1)I=J. Thus on ker N (orthogonal to the constants), the only possible eigenvalues are 7 and −8. That kernel has dimension 2970−(1+5·54)=2699. The zero trace of D forces their multiplicities to be 1454 and 1245. Since degree 52 occurs only once, R is connected.

At Hoffman–Singleton the exact same calculation has q=5. The constant/sum-zero eigenvalue of NN^T vanishes, so the −3 part is absent from the image; the two pentagon frequencies each have multiplicity 8 there. The remaining three dimensions all have adjacency eigenvalue 2 by the trace equation. Thus the residual graph is four 5-cycles: it is 2-regular with four components on 20 vertices and girth at least five. In particular the spectral argument independently explains the residual part of the earlier 1,260-pentagon census once the flatness is known. Petersen's q=1 has no residual vertices.

The jump from q=5 to q=55 is a rank jump in a named Gram block: the formerly invisible constant-column, sheet-difference modes turn on and appear at the new adjacency eigenvalue −3. This shows precisely which Hoffman–Singleton intuition survives and which fails, without assuming uniformity of the hypothetical graph's marked pentagons.
