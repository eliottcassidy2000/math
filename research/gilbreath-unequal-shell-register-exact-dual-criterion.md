# Exact unequal-register criterion for the marked shell law

The [simultaneous shell threshold](https://github.com/eliottcassidy2000/math/blob/783f339b819bc65c83ffdc3269b9ad9ebfe90964/research/gilbreath-multiprime-shell-exact-simultaneous-threshold.md) handles common moduli using one uniform estimate. Here is an exact test with arbitrary unequal moduli, extending the [two-prime sufficient bound](https://github.com/eliottcassidy2000/math/blob/e0aa1e1fa25051713458e85f5d98f878ac2df360/research/gilbreath-two-prime-anisotropic-growing-exponent-registers.md). Take positive exponent weights a_1,…,a_d,b, normalized slope α_i=a_i/b, height T→∞, 0<h=ℓ/b≤1, moduli M_i≥1 on n_i and M_0≥1 on m. All parameters except the weights can vary arbitrarily with T. Define
```
D = min( T/max_{i≥1} M_i ,
         inf_{q≥1} max( hq/M_0 ,
                        max_{i≥1} (T/M_i)||q M_i α_i / M_0|| ) ).
```
The full marked shell law, with relative counts and joint simplex-share and depth distributions uniformly in the residue classes, holds **if and only if D→∞**. More explicitly, each class has leading count ℓT^d/(d! b∏a_i∏_{i=0}^d M_i), and a fixed box of depth/share marks multiplies this by its limiting volume fraction. Failure of D→∞ along a sequence already makes a fixed interior marked box empty in the zero residue class on a subsequence. This necessity is for the joint law; it need not make the entire shell empty.

## Uniform upper estimate

Use coordinates x=n/T and y=(α·n+m−T/b)/h. Each exponent residue class maps to a coset of the lattice with vectors
```
( (M_i z_i/T)_{i≥1}, (Σ α_i M_i z_i + M_0 z_0)/h ),
```
for integer z_i. Its dual vectors have last coordinate hq/M_0 and other coordinates (T/M_i)(v_i−q M_i α_i/M_0). Minimizing the infinity norm with q=0 gives the first term of D; minimizing over q≠0 gives the second. Thus D is exactly its shortest dual length in infinity norm.

The admissible set in (x,y) is a bounded polytope tending to K={x_i≥0, a·x≤1, −1≤y≤0}; the exact inequalities are x_i≥1/T and a·x≤1−b/T+(bh/T)y. Every fixed box of marked shares and depth corresponds to intersecting this polytope with fixed axis-aligned restrictions on the first d shares and on −y. The last share is 1−a·x+O(ℓ/T); it is recovered in the limit. Lattice transference gives covering radius O(1/D), independent of the affine coset. For any such marked box, Voronoi cells meet its boundary only in a neighborhood of volume O(1/D). The relative-to-full-class error is O(1/D+1/T), uniformly in the residue and in the shell placement. In particular the discrete register also converges to uniform in total variation.

## Converse from a bounded dual character

If D stays bounded, choose a nonzero bounded dual vector ξ_j along a subsequence. In the zero residue class, including the vertical translation by −T/(bh), all points satisfy ξ_j·(x,y) ∈ θ_j+Z for a single phase θ_j. If ξ_j tends to a nonzero vector, pass to a subsequence of phases on the circle. Inside the fixed bounding box only finitely many of the limiting parallel hyperplanes occur. Choose an open box of marks with positive volume and compact closure in the interior of K disjoint from them. It eventually has no points.

If ξ_j→0, the range of ξ_j·(x,y) on the fixed bounding box has length tending to zero. Either infinitely often no hyperplane meets it, or exactly one can meet it. In the latter case normalize by ||ξ_j||, and pass to a limit of the unit normals and of the offsets (bounded because the hyperplanes meet the box). There is again an interior marked box disjoint from the limiting hyperplane. This contradicts the joint law with relative counts, whether or not the full class was populated. The argument works even when the placement of T is prescribed and varies along the sequence.

## Recovering the two-free-coordinate rule near the density scale

If M_0=1 and a nonempty subset F of the other exponents is unmarked, the q≠0 term is at least max(hq,T max_{i∈F}||qα_i||). If those free slopes satisfy max_{i∈F}||qα_i|| ≥ c q^(−τ), then it is ≫(Th^τ)^(1/(τ+1)). Thus every other modulus may be o(T) with no thickness penalty beyond the free subset condition. This is the lattice form of the [free-pair slicing result](https://github.com/eliottcassidy2000/math/blob/42a3d8a58b8fa43750cea98cef1b2ace17a7a024/research/gilbreath-shrinking-shell-growing-exponent-registers.md); it also works with a simultaneous approximation bound from several free factors. With no free coordinates the weighted dual expression, rather than just the largest modulus, gives the necessary test.

This addresses wheel-phase boxes and their named exponent register, not actual prime runs.
