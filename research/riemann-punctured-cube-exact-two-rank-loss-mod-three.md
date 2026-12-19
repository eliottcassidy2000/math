# One eighth: sharp density for hiding two ternary rank losses in a Boolean cube

Let S be a subset of the d-cube, and use affine rows (1,x). For d≥5, if these rows have full rank d+1 over F₂ but rank at most d−1 over F₃, then |S| ≤ 2^d/8. Equality is attained for every d ≥ 8.

## Four directions give the upper bound

Take two independent affine equations over F₃ vanishing on S. Their linear parts are independent: otherwise a nontrivial constant equation would vanish on the nonempty S. Regard their values as one function F from the cube to F₃². The four projective directions of linear forms on F₃² give four affine hyperplanes, each containing S. By [the one-loss bound](https://github.com/eliottcassidy2000/math/blob/7195b568dcccd1482391fcaddf0eaa7846a56b23/research/boolean-cube-sharp-odd-only-rank-loss-after-puncturing.md), each holds at most 11·2^(d−5) cube vertices: containing S excludes containment in a binary affine hyperplane. Each vertex outside the common zero set lies in exactly one of the four; each vertex of the common zero set lies in all four. Therefore the sum of the four counts is 2^d + 3·|F⁻¹(0)|. Comparing with 4·11·2^(d−5) gives |S| ≤ |F⁻¹(0)| ≤ 2^(d−3).

The upper-bound assertion here is for d≥5; smaller dimensions are not needed for the sharp range.

## Two bits per projective direction realize equality

Use the four directions v₁=(1,0), v₂=(0,1), v₃=(1,1), v₄=(1,−1). With a pair of bits (aᵢ,bᵢ) for each direction, write zᵢ=aᵢ+bᵢ−1 over F₃ and keep exactly the vertices satisfying Σ zᵢvᵢ=0. The map on z has a two-dimensional kernel. Each nonzero kernel word has weight exactly three: weight one or two is impossible, and fixing any one zero coordinate leaves exactly one antipodal pair of nonzero solutions, by the unique dependence among the remaining three directions. This accounts for all eight nonzero kernel words.

The zero word has 2⁴ lifts (each bit pair is unequal); each nonzero word has two lifts (its one zero coordinate). Thus there are 16+8·2=32 vertices. Over F₂, the 16 unequal-pair vertices have affine differences spanning the four pair flips. Quotient by pair flips by projecting to the four pair parities. Relative to the zero word these parities change by the four possible weight-three vectors. Those form the columns of J+I over F₂, an invertible matrix since (J+I)²=I in dimension four. Thus the binary affine rank is 9. The two displayed equations give rank at most 7 over F₃. To see equality, the four pair-flip directions already occur as affine differences over F₃; quotienting by them via pair sums leaves the two-dimensional z-kernel. Free extra bits add equal rank over both fields and preserve the density.

The four directions are the full projective line over F₃. Their common kernel is not a product of two independent five-coordinate fixtures: that would retain only (11/32)² rather than 1/8. This is an ordinary integral affine-row calculation, not a Frobenius comparison.
