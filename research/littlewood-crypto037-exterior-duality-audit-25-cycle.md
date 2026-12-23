# 037: Exterior duality audit and complete 25-cycle torsion order profile

Scope: [000037-dual-distance-not-sufficient](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000037-dual-distance-not-sufficient) is cryptographic; manifest only inspected. Independent hyper-tournament lattice geometry.

**Corrections to prior two sessions.** [035 corrected](https://github.com/eliottcassidy2000/math/commit/cb6cf829e67de6985870ab2c22f9a6b2123527e6): at grade 2p, degree -1 vanishes; degree 0 is an extension of C_(q/p) by (C_p)^(M-k+1), not a direct sum across Tate degrees. The named pair-map injectivity proof stands. [036 corrected](https://github.com/eliottcassidy2000/math/commit/ec2704fbdf57aac51e6b146f2a23ecbeed78e5bf): its one-dimensional kernel on the named pair subgroup stands, but the full input contains the cyclic extension. Thus the third map has rank M-k+ε, ε∈{0,1}, degree0 dimension T-M+k-ε, and degree -1 order p^(a-ε). For a single 25-cycle, duality below forces ε=1 at grade15, so coinvariant torsion there is C5, not order25.

## Exterior duality
Let Q=Z^n/Z·1 and D=n-1. The natural perfect pairing Λ^r Q × Λ^{D-r} Q→det Q identifies Λ^{D-r}Q with the integral dual of Λ^rQ twisted by det π. For odd-order π, det π=+1. Hence the Smith factors of π-I in complementary grades are identical: the two matrices are A-I and A^{-T}-I, and the latter is obtained from (A-I)^T by multiplying by the integral invertible -A^{-T}. Their entire cokernels agree, including free rank and torsion type. This duality is exact, not merely an equality of orders. For even-order π of determinant -1, the corresponding relation is instead between π-I and π+I in complementary grades.

## All grades at q=25, k=1
D=24. There are now exact torsion orders for every grade, using 032,034, corrected 035 for grades ≤12, then complementary duality. The table lists the torsion group when known; E denotes an order125 abelian group fitting 0→C5²→E→C5→0, i.e. C5³ or C25×C5.

| r (or 24-r) | torsion |
|---|---|
|0|trivial|
|1|C25|
|2|trivial|
|3|C25|
|4|trivial|
|5|C5|
|6|trivial|
|7|C5|
|8|trivial|
|9|C5|
|10|trivial|
|11|E|
|12|trivial|

In particular grade15 (dual to9) is C5; grade13 (dual to11) has E. This checks the third breakpoint: M=2,T=2, k=1 implies ε=1. The torsion type at grade11/13 is the only remaining uncertainty in this family. The rational free ranks can be computed independently by the cyclic character formula
f_r=(1/q) sum_{d|q} φ(d)[t^r] ((1-(-t)^d)^{n/d}/(1+t)),
valid for one q-cycle, or k q-cycles with n=kq. This follows from the eigenvalues of each d-cycle and deletion of the trivial factor. It respects complementary duality.

## Structural dictionary
This is a sharpened simplex mirror for the old rhombic/truncated-octahedron reflection, self-converse tournament geometry, and Bott phase vs free gluing. Crucially a duality identity can reject a plausible local recurrence while keeping its verified local incidence proof. It complements the recent peer work on named representation multiplicities and the user's instruction to prove problems in terms of each other rather than count coincidences. No cryptographic assertion or conjecture resolution.
