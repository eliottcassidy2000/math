# Exactly which tesseract orientations attain the 24-cell's rank-five bound?

Normalize the 24-cell to P={|x_i|≤1, Σ|x_i|≤2} in R⁴. Its equal-volume tesseract has edge length s=8^(1/4); put λ=s². The rational move rank is the dimension of the Q-span of differences of the translations actually used. There is a finite polyhedral translation dissection of rank five to a specified oriented tesseract **if and only if** its four edge vectors can be ordered b₁,…,b₄ so that for each j=2,3,4 there is a rational vector
```
r_j ∈ b_j + span_R(b_1,…,b_(j−1)).
```
Equivalently (b₁,b₂,b₃,b₄) is the unnormalized Gram–Schmidt frame of (b₁,r₂,r₃,r₄). In particular the rank-five orientations form a **countable dense set**. This is a rank statement, not a six-translation construction.

## Necessity: the flags now give a rational triangular matrix

The [24-cell quadratic flag argument](https://github.com/eliottcassidy2000/math/blob/39f5a454996fed9fb47e7bebb1e38b48a0cb3804/research/mondrian-four-dimensional-24-cell-quadratic-flag-six-translations.md) puts Q⁴ in the move span V. [Euler's successive projected flags](https://github.com/eliottcassidy2000/math/blob/main/research/euler-mondrian-24-cell-projected-flags-nine-lower.md) give an order of the axes in which a lift in V exists in b_j+span_R(b₁,…,b_(j−1)) for every j. The first gives b₁∈V. Its norm squared is irrational, so at rank five V=Q⁴+Qb₁. For each later lift subtract its rational multiple of b₁ in this direct sum. This doesn't affect its projection onto the remaining axes, and the result is the required rational r_j.

In any such rank-five cut, precisely one edge direction (up to sign) can have its full edge vector in V. Two orthogonal ones in V would have a nonzero rational combination in Q⁴, whose squared norm would be λ times a positive rational, a contradiction. This is about full edges in V, not just the individual projected lifts.

## Sufficiency: replace the special box by a rational common parallelepiped

Take a triangular frame as above. Let L'=Zb₁+Zr₂+Zr₃+Zr₄. Its covolume is 8 because the change from the b frame is unit triangular; the prescribed tesseract is a fundamental domain by reducing coefficient coordinates from 4 back to 1. The map l(x)=det(x,r₂,r₃,r₄)/det(b₁,r₂,r₃,r₄) has rational coefficients: the denominator is ±8. Choose u∈Q⁴ with l(u)=1. The lattice L₀=Zu+Zr₂+Zr₃+Zr₄ also has covolume 8. Its basis parallelepiped B₀ is fundamental for *both* lattices: in the (u,r₂,r₃,r₄) coordinates, the alternative first generator b₁ has first coordinate 1 and arbitrary other coordinates. Reduce that coordinate first, then the other three.

The normalized 24-cell is fundamental for L=2Z⁴ ∪ ((1,1,1,1)+2Z⁴), as in [Euler's nine-wrap note](https://github.com/eliottcassidy2000/math/blob/main/research/euler-mondrian-24-cell-nine-wrap-box-construction.md). Both L and L₀ are rational, so M=L+L₀ is a lattice and the indices [M:L]=[M:L₀] agree. Over almost every point of a fixed fundamental parallelepiped of M there are exactly that many lifts in P and in B₀. Match the two finite lists of lifts in any fixed order. Only finitely many translates meet the bounded parallelepiped, so the lists are constant on cells of a finite polyhedral refinement. Translating each matched piece by its rational M displacement gives a genuine dissection P→B₀ (use closures for boundaries). Wrap B₀→tesseract with L'. All net moves then lie in Q⁴+Qb₁; the flag lower bound gives exact rank five.

This generalizes [the explicit exceptional frame](https://github.com/eliottcassidy2000/math/blob/main/research/mondrian-24-cell-exceptional-orientation-rank-five-sharp.md), where u=e₁ and r_j=2e_j.

## Countability and density from a three-step squared-distance law

For a fixed independent rational ordered triple r₂,r₃,r₄, let D_j be the Gram determinant of its first j vectors, with D₀=1. Put S_j=λ^(j+1)/D_j for j=0,1,2,3. If w=b₁ completes the triple to a qualifying frame, the Gram determinant of (w,r₂,…,r_(j+1)) is λ^(j+1). Computing that determinant by removing the first j rational directions instead gives D_j times the squared distance of w to their span. Therefore those four squared distances are exactly S₀,S₁,S₂,S₃. In the orthonormal flag of the rational triple (and its perpendicular line), the four coordinate squares of w are
```
S_0−S_1, S_1−S_2, S_2−S_3, S_3.
```
Conversely if these are nonnegative, any sign assignment gives those Gram determinants back, so Gram–Schmidt has four squared lengths λ. Equality of successive S_j is impossible since D_j/D_(j−1) is rational and λ irrational. Thus a rational triple qualifies exactly when D_j/D_(j−1)>λ for j=1,2,3, and then gives 16 signed choices for w. This proves countability.

For density, start with *any* orthogonal equal-length frame b₁,…,b₄. Take the real trial vectors r_j*=b_j+b₁ for j=2,3,4. Their leading Gram determinants are D_j*=λ^j(j+1) by the determinant of I+J. Thus the strict tests hold, with S_j*=λ/(j+1); all four coordinate squares of b₁ in the corresponding flag (including its perpendicular line) are positive. Approximate the real triple by rational triples. The strict tests persist, and one can choose the signs and the local perpendicular unit vector continuously to recover w approaching b₁. The resulting Gram–Schmidt vectors approach b₂,…,b₄ because the prefixes stay independent. Hence the rank-five locus is dense, even though a generic orientation has the stronger rank-eight lower bound. The phenomenon is an arithmetic discontinuity of the exact seam condition, not a bound on numbers of pieces under approximation.
