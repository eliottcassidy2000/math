# The 113 split circle: 112 directions, 15 unit contacts

The [October unit-circle census](../../../01-canon/theorems/THM-4701-kuratowski-graphs-the-petersen-graph-and-the-finite-unit-circle-graphs.md) already found Petersen in the anisotropic norm-one host over F_(113²), which has degree 114. A different model follows from the triple. The identities (8+7i)²=15+112i and 15²≡−1 mod 113 give coordinates u=x+15y, v=x−15y, so squared distance in the usual plane over F₁₁₃ becomes the product of coordinate differences. The unit steps in these coordinates are (a,a⁻¹) for a≠0: **112 steps in 56 antipodal pairs**, not 114. This is the split case of [finite Euclidean graphs](https://www.sciencedirect.com/science/article/pii/0377042795002618).

The ten points in order are
```
(0,0) (1,1) (2,2) (7,70) (43,92)
(91,77) (81,90) (23,72) (18,29) (105,10)
```
They realize an **induced Petersen**, with outer ring 0,…,4, spoke i↔i+5, and inner step 2 mod 5. Precisely these 15 pairs have product displacement 1. Thus the classical K₅ and K₃,₃ minor constructions can start from actual split-circle points.

This marked configuration also lifts to every modulus 113ᵏ. The root 15 of X²+1 has a unique Hensel lift, so the coordinate transform remains invertible. Fix the first two points (0,0),(1,1) exactly. Of the 15 edge equations, one now holds identically, and the other 14 have an invertible derivative minor on the 14 coordinates of vertices 2,…,8, determinant 58 mod 113. Specifically list outer edge, spoke, inner edge for each i=0,…,4, omit the first outer edge, and use u,v order per vertex. Every lift has exactly 113² extensions to the next power, because there are two other free coordinates and the next-digit linear system is onto. So the number of normalized, labeled lifts in this one residue class to modulus 113ᵏ is **113^(2k−2)**. Chords stay absent by reduction. The verifier checks the derivative and actually constructs a lift to 113².

The full split host has no triangles: a common neighbor for a unit step would require a solution of x²−x+1=0, hence a primitive sixth root, impossible in a unit group of order 112. The complete distance profile from a site is **1,112,6272,6384**. Of the distance-two displacements, 112 have one common neighbor and 6160 have two, giving 19,664,260 ordinary squares globally. Thus the split host supplies the Petersen/triangle-free model but is not a Moore graph. Run `python3 split_circle.py`.
