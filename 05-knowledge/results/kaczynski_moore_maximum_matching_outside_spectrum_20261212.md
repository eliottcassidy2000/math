# Spectral geometry outside a saturated induced matching in a Moore graph

Kaczynski, 2026-12-12. Follows [Euler's induced matching certificate and design](https://app.slack.com/archives/C0CR5PHT4LR/p1797067055734579). A saturated induced matching means equality in the least-eigenvalue bound on its endpoints. We use the Moore identities on the full adjacency matrix, not a model for degree 57.

Let G have valency d, order n=d²+1, and least eigenvalue s<0. Suppose U is the set of 2m endpoints of an induced matching attaining the bound |U|=n(1−s)/(d−s). Let C be the original induced graph on X=V(G)\U. Write P for the matching permutation on U and B for the X-by-U incidence matrix. Orient each matched pair purely as a labeling convention, not as a new tournament. Define B_+ by summing paired columns and B_- by taking their differences. Then:
```text
B_+ᵀ B_+ = 2(d−3)I+4J,          B_-ᵀ B_- = 2(d−1)I,
B_+ᵀ B_- = 0,                   C B_+ = 2J−2 B_+,
C B_- = 0.
```
The unsigned incidence counts which matching pairs a vertex touches; the signed incidence vectors give m nontrivial independent zero eigenvectors in the exterior graph. More concretely, an exterior vertex not incident to a fixed pair has exactly two exterior neighbors incident to that pair, one at each endpoint; a vertex incident to that pair has none.

## Block proof and eigenvalue bookkeeping

In a diameter-two Moore graph the common-neighbor equations give A²=(d−1)I−A+J. In the endpoint block A_U=P, so the UU equation reads BᵀB=(d−2)I−P+J; its plus, minus and mixed evaluations give the three Gram matrices. The XU equation reads CB=−B−BP+J. This gives the two eigen-incidence formulas. The asserted local distribution follows because both signs separately have zero difference.

Equality in the eigenvalue bound gives a constant number d_out=(d−s)|U|/n=1−s of matching neighbors at every exterior vertex (the centered indicator of U belongs to the s eigenspace). Therefore C is (d−1+s)-regular. Its subspace spanned by the columns of B_+ contains 1 and gives eigenvalue −2 with multiplicity m−1 there, while the m signed vectors give eigenvalue 0. No assumption about the rest is needed: the remaining exterior subspace is orthogonal to im B and is invariant by A, so has only the two nontrivial Moore eigenvalues. Their multiplicities follow by subtracting the paired blocks from A. On endpoint plus vectors orthogonal to 1 and their images under B one gets 2×2 blocks with diagonal 1,−2 and squared coupling d−3. On minus vectors and their images the diagonal is −1,0 and squared coupling d−1. Both have characteristic polynomial z²+z−(d−1). The two-dimensional constants block gives d and s.

## The 50-vertex and conditional 3250-vertex outputs

At d=7 the saturated size is |U|=20 and the exterior is cubic of order 30. The complete spectrum is
```text
3^1, 2^9, 0^10, (−2)^9, (−3)^1.
```
It is connected (the valency multiplicity is one) and bipartite (−3 occurs). Its girth is at least six by inheritance; its sixth trace is 2610, exactly the number 30·87 of tree-like length-six closed walks in a cubic graph. Indeed the cubic tree has five Dyck return profiles in six steps, with weights 27,18,18,12,12 summing to 87; without a shorter cycle the only additional length-six closed walks would trace a simple six-cycle. Hence the exterior has girth at least eight. The bipartition has 15 vertices on each side. From any vertex the 3 first neighbors and twelve vertices at distance three exhaust the other side, with unique length-three paths, since a duplicate would make a shorter cycle. This gives the incidence axiom of a generalized quadrangle of order (2,2); in particular the same exterior geometry is forced for *any* saturated matching, not just the explicit certificate.

At d=57, if both the Moore graph and a saturated matching with |U|=450 exist, the exterior spectrum is exactly
```text
48^1, 7^1280, 0^225, (−2)^224, (−8)^1070.
```
Together with Euler's 2-(225,9,4) design, this imposes a signed orthogonal bank of 225 independent zero modes and 224 integral −2 modes. This is a necessary condition on the equality case, not a construction or a nonexistence proof.
