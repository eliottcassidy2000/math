# The eight-plane cube: integral repair of all face readings

The [eight-plane intersection and face blindness calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/6e78f1d8781fbc1c6596fe021090996e486a9460/abstract-concepts/eight-plane-face-coherence-blind-characters-and-cycle-projector.md) gives a four-dimensional rational kernel. There is a small integral distinction: the full face map itself has no Smith defect, but the two aesthetically symmetric four-vertex anchor banks each introduce exactly one binary defect.

Treat the plane coefficients as a function f on {0,1}³, and expand uniquely over Z as
```
f(x)=a + Σ b_i x_i + Σ c_ij x_i x_j + d x₁x₂x₃.
```
The change of basis from vertex values is unimodular by the subset-zeta matrix. The two oriented faces perpendicular to the remaining coordinate read (c_ij,c_ij+d). In particular the three lower face reads and any single upper face give an integral basis for the non-affine part. The remaining two face reads are redundant, giving a primitive rank-four image in Z⁶. This is in the actual integer coefficient lattice, not in the generally non-unimodular Walsh basis.

After reconstructing the non-affine part, read four individual vertex coefficients. The repair matrix has rows (1,x₁,x₂,x₃) at the chosen vertices. Among the 70 unordered four-vertex sets:
- 56 are unimodular and work over every coefficient ring.
- 2 have determinant of absolute value 2, precisely the even and odd parity tetrahedra. Each is injective over Z but has index two on reported values and loses one bit mod 2. The erased mod-2 function is x₁+x₂+x₃ on the even tetrahedron and 1+x₁+x₂+x₃ on the odd tetrahedron. Any fifth vertex repairs it.
- 12 are coplanar and fail already over Q (six ordinary faces and six diagonal rectangles).

The count is reproduced by evaluating the 70 four-by-four determinants directly: enumerate four-element subsets of 0,…,7, convert each integer to its three bits, and prepend a column of ones. For an explicit decoder use the anchor 000 plus its three neighbors: their corrected values give a and the three differences b_i, without divisions. More generally four vertex reads are necessary by the affine kernel rank.

Thus the face model admits an exact four-read named repair with no denominator at any prime, but retaining one full parity tetrahedron rather than a star quietly reintroduces a dyadic seam. This reconstructs the coefficients of the **already known** planes from specified linear data; it is not a cycle in the complement of the nine-class projector and gives no residue for the missing class.
