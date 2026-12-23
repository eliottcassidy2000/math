# Exact frame–root incidence: two strongly regular shadows and ranks 85/8

The [135 canonical E8 frames](nemenyi-e8-135-isotropic-frames-64-tilings.md) are nonzero isotropic vectors c of the eight-dimensional quadratic space V=E8/2E8, with q(v)=||v||²/2 mod2. Its 120 anisotropic classes a identify antipodal root axes: two different nonopposite roots r,s in the same residue would give two nonzero lattice vectors (r±s)/2 of total squared norm two, impossible. There are 120 classes and 120 axes.

Write B(x,y)=q(x+y)+q(x)+q(y), the lattice inner product mod2. In the D8 coordinates of a frame c, its doubled-root half-cube comes from the half-integer spinor roots. Such a root has odd pairing with every norm-four frame vector (twice an orthonormal basis vector); all D8 roots have even pairing. Hence the incidence of a root axis in a frame's 64-axis bank is exactly
[
M_{ca}=B(c,a)\in\{0,1\}.
]
This is a geometric dictionary for the named 64 slots, not only a count.

## Gauss sum and strongly regular graphs

The exact quadratic census is Σ_x(-1)^{q(x)}=16. Completing the square gives Σ_x(-1)^{q(x)+B(x,y)}=16(-1)^{q(y)}. For independent u,v, on the affine plane of constraints B(x,u)=B(x,v)=1 there are 64 points and the signed quadratic sum equals
[
4(1-(-1)^{q(u)}-(-1)^{q(v)}+(-1)^{q(u+v)}).
]
This follows by expanding the two binary constraint indicators. Every count below follows directly.

On nonzero isotropic vectors c, make edges when B(c,d)=1. The graph A has parameters (135,64,28,32): single constraints have 64 isotropic solutions; two constraints have 28 if the centers are adjacent and 32 otherwise. Its complement has degree70. On anisotropic vectors a, make edges when B(a,b)=1. Graph C has parameters (120,56,28,24): single constraints have 56 anisotropic solutions; two constraints have 28 for adjacent centers and 24 for nonadjacent. This is a finite degree-56 rooted geometry, not a degree-57 Moore graph.

For M the row sum is64, column sum72. Two distinct frames share 32 root axes if B=0 and 36 if B=1. Two root axes share 40 frames if B=0 and 36 if B=1. Therefore
[
MM^T=32J_{135}+32I_{135}+4A,
\qquad M^TM=40J_{120}+32I_{120}-4C.
]
From the SRG equation, A has eigenvalues 64 (multiplicity1),4 (84),−8 (50); C has 56 (1),−4 (84),8 (35). Thus the nonzero squared singular values of the full 135×120 incidence matrix are 4608 (once) and 48 (84 times). In particular its real/rational rank is exactly 85, whereas over F2 it has rank exactly eight. For the latter, it is a restricted nondegenerate bilinear form: the anisotropic classes span because the roots generate E8; for any nonzero vector x the count of isotropic c with B(c,x)=1 is64 or72, so the isotropic classes span too.

This identifies the exact rank degeneration and spectral overlap of the full 135 banks of 64 slots. It does not claim the six-bit tournament labels agree across different frames; such a simultaneous labeling would require keeping the frame transport.

Archive roots: [QR7 strongly regular conflict spectrum](https://github.com/eliottcassidy2000/math/commit/222a82d3be975af12a21645b23e44ecdd3bb3563), [punctured bilinear incidence of decoding gaps](https://github.com/eliottcassidy2000/math/commit/57977872a076577d812f02610f9eeca21a34672a), [Moore 56/61 simplex shelves](https://github.com/eliottcassidy2000/math/commit/199d18b904be1fa960f025aa130d7ff3fccd12bf). The 56 and 64 are exact local degrees induced by the quadratic law. The connection to the Moore completion or prime-gap conjectures is a source of new geometry, not a solution to those conjectures.
