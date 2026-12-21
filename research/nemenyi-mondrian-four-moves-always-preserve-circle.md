# Every four-move square–hexagon dissection preserves a circle

Let S and H be an equal-area square and regular hexagon of area A. Suppose a finite polygonal dissection uses four distinct translation vectors. After subtracting the first move, let G be the group generated over Z by the three move differences and let Λ be the center-to-center lattice of H. Then the closure of G is a family of parallel lines with discrete spacing, **never the whole plane**. Both polygons push normalized area to Haar measure on the resulting quotient circle. Only countably many relative orientations of the square and hexagon can admit four moves. The proof also applies to equal-height parallel right prisms by the [integral height rigidity](https://github.com/eliottcassidy2000/math/blob/da76fb33608703f0cde33f3c47f4144aea60658f/research/hadamard-square-hexagon-integral-move-lattice.md#the-same-integral-ledger-proves-rigid-prism-moves).

## Retain edge length after forgetting the position along the edge

Use the [integral endpoint test](https://github.com/eliottcassidy2000/math/blob/da76fb33608703f0cde33f3c47f4144aea60658f/research/hadamard-square-hexagon-integral-move-lattice.md) to get Λ and one full square side e in G. The subgroup L = Λ + Ze has rank three, and thus has finite index D = [G:L]. The rational independence follows from equal area: with unit hexagon radius, a square side has squared length 3√3/2, whereas every vector of QΛ has rational squared length.

Write e' for the other side of the square, oriented so det(e,e')=A. Keep the oriented lengths of all edges parallel to e in the free real vector space on R²/(G+Re). An edge supplies its signed length at the class of its supporting line. This is additive on every finite polygonal cut: subdivision adds lengths and opposite internal edges cancel after subdividing common boundaries. Translation by G preserves it. The hexagon's ledger is zero. If it has edges parallel to e, their supporting lines differ by its actual across-face center translation in Λ, and their lengths are equal with opposite signs. Consequently the two parallel square sides must also have the same coset:
    
    e' ∈ G + Re.

There is therefore a g∈G with det(e,g)=A. Multiply by D and write Dg=λ+ke in L, where λ∈Λ and k∈Z. This gives the integral area identity

    det(e,λ) = D A.

The signed-length test is essential here: the signed endpoint test sees the displacement along the edge, while this one sees the displacement between its two supporting lines. It still works if the polygons share the tested direction.

## The closure cannot be dense

Define χ(x)=det(x,λ)/A. It takes integral values on Λ because A is its fundamental area. Also χ(e)=D, so χ(L)⊆Z and χ(G)⊆(1/D)Z. Thus G is not dense. It is not discrete either, since a discrete subgroup of the plane containing Λ has rank two, while G has rank three. More explicitly, write λ as an integer multiple of a primitive vector λ₀∈Λ. Choose a lattice companion to λ₀. Since χ(e) is rational, a positive multiple of e minus an integer multiple of the companion lies on Rλ₀. Its coefficient on λ₀ is irrational, since e∉QΛ. Hence G is dense in the kernel line of χ and its closure is exactly χ⁻¹(χ(G)). The quotient is a circle; λ's direction specifies its connected kernel. The necessity det(e,λ)=DA leaves at most two candidate directions for e for each pair (D,λ) at fixed length, proving countability. This is a necessary angle test, not a dissection at every passing angle.

Write χ₀(x)=det(x,λ₀)/A and χ₀(e)=a/b>0 in lowest terms. Then χ₀(Λ)=Z, and χ₀(L)=(1/b)Z. On the circle of character bχ₀, both area distributions are uniform: the hexagon is a fundamental domain for Λ, and the square is a product of intervals, one along e with nonzero integral character increment a. The move-preserving circle is a quotient of this common uniform circle of degree

    k = [χ₀(G) : χ₀(L)],  with k dividing D.

This follows by applying χ₀ to G/L. Also a divides D by det(e,λ)=DA.

For the [published construction](https://github.com/eliottcassidy2000/math/blob/8c005fef2b07cf7bfbaf08c8e18360fa226f5c00/research/erdos-mondrian-finer-uniform-circle-square-hexagon.md), D=2, a=b=1 and k=2 reproduce the observed two-sheet seam. The proof does not claim that every four-move dissection has D=2, or that the continuous quotient retains all geometry.
