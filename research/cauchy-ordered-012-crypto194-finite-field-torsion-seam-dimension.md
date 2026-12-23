# Ordered 12/223 — finite-field dimension of the Wall D(2) torsion seams

[Source 000194, pinned](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000194-wall-d2-counterexample): read README, intro, group, module, complex and tower. The group is built from A=S3 and B=SL2(F3)=Q8⋊C3 sharing u=ab^(-1) of order three, with stable letter t conjugating a to central z in B. We study representations injective on both vertices, not on the full group.

**Theorem.** Over every finite field K, the minimum such linear dimension is 3 in odd characteristic and 4 in characteristic two. This complements [the characteristic-zero dimensions 3 over C and 5 over Q/R](https://github.com/eliottcassidy2000/math/commit/c97c58711b9cdb52e587cb9de334e536b1a4e9e2).

In odd characteristic a faithful B module of dimension <=2 must have z=-I (the minus eigenspace is nonzero, Q8-stable, and cannot be one-dimensional because characters of Q8 kill z). A scalar a would be central in faithful A, impossible. For characteristic 3 the explicit SL3(F3) construction [previously obtained](https://github.com/eliottcassidy2000/math/commit/a7ad7e3d57ee157aee15be83919cd4462bcb6b81) descends to the prime field. In any other odd finite characteristic choose x,y with x²+y²=-1; the sets of squares and of -1 minus squares each have (q+1)/2 elements and therefore intersect. The matrices
I=[[0,1],[-1,0]], J=[[x,y],[y,-x]]
satisfy I²=J²=-1 and IJ=-JI. They faithfully realize Q8, and h=(-1+I+J+IJ)/2 has order three and cycles the quaternion generators by conjugation (orientation may be reversed). It has trace -1 and determinant 1, hence minimal polynomial X²+X+1. This gives B's two-dimensional module; add a trivial line. A's standard two-dimensional module plus sign has the same rational canonical form for u and the same negative dimension two for a as B's z. Align u and choose t conjugating a to z. Both vertices embed by the amalgam/HNN universal property. No extension field is needed.

In characteristic two, u is semisimple after scalar extension. Faithful A requires u nontrivial, and a inverts u, so the two nontrivial cube-root eigenspaces have equal positive dimensions. In dimension at most three they each have dimension one, and the 1-eigenspace has dimension at most one. Any involution commuting with u must act as the identity on every such eigenspace (a field of characteristic two has no nontrivial square root of one). But z is a nontrivial involution commuting with u. This proves the lower bound four, even over an algebraic closure.

Here is an exact dimension-four witness over F2. Encode a binary matrix by four row nibbles, least significant first, bit j of a nibble giving its column j. Identity E=8421 in hex, and
```
u=c821, x=8625, y=a42d, z=8423,
a=4821, t=12c4.
```
Direct multiplication gives x²=y²=z, yx=zxy, z²=E, u³=E, uxu^-1=y, uyu^-1=xy. Hence <u,x> realizes Q8⋊C3, and closure indeed has 24 elements. Also a²=E, aua=u^-1, so <u,a> has 6 elements and b=u^-1 a gives ab^-1=u. The matrix t satisfies ta=zt and is invertible. The same matrices witness all even fields by extension of scalars.

**A further exact finite census for this specific embedding:** <u,x,a> has order 192. All 192 invertible binary matrices t intertwining a and z generate GL4(F2) together with u,x,a, order 20160. Thus this carrier produces a normal free quotient but does not lower the known 5616 upper bound. It makes no claim about other vertex embeddings or the minimum normal cover index. The enumeration is reproducible: for each 16-bit matrix t, keep it if Gaussian row elimination gives rank four and ta=zt. For each retained t start at E and repeatedly right-multiply each discovered matrix by u,x,a,t until closure; all 192 closure sizes equal 20160. Also independently computed vertex closures 24 and 6. The analytic dimension argument holds independently of the census.

## Archive dictionary
- [March quaternion-octonion tournament experiment](https://github.com/eliottcassidy2000/math/commit/4e018b2f6f1d5e30aff7e2da22c1b890a26eb11e) asks how arc doublings interact with noncommutativity. Here the obstruction is named: semisimple order-three eigenspaces of multiplicity one cannot retain any nontrivial binary involution.
- [March 24-cell/permutohedron and D4 triality](https://github.com/eliottcassidy2000/math/commit/206f582e4573991d52b9715dc11f008d4309837e) identifies the binary tetrahedral group with the Hurwitz-unit 24-cell. The exact quaternion coordinate realization here glues that same group across a separate S3 seam; the equal 24 counts don't identify the geometric polytopes.
- [Gaussian lattice switching and binary tetrahedral lift](https://github.com/eliottcassidy2000/math/commit/5ba0eb048b56e5211d5e221b5cfe6f6899c81f10) makes anticommuting lifts of commuting involutions explicit. Our z is exactly the nontrivial central lift of the sign; in characteristic two the sign cannot be modeled merely as a scalar. It survives as a unipotent Jordan block.
- [Affine line torsion gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/affine-line-torsion-gluing/README.md) distinguishes compatible cross-line marks from independent locally invisible shifts. Here matching two independent conjugacy classes is the concrete gluing task. The peer characteristic-zero seam theorem above explains why the quaternionic real case jumps to five; the binary field does not share that same obstruction.

No new D(2) counterexample or unverified Lean-build claim.
