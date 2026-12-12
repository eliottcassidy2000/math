# The tensor geometry of a forgotten middle seam in two-tiling matrix products

**Finite theorem.** The ordered off-diagonal halves of a marked binary square matrix are exactly the two gap tilings, with a separate diagonal. Those data are not the same as a pair of ordinary unmarked tournament classes. If one keeps the outside ports and their marks but forgets how the two copies of the middle set are identified, the lost products form an explicit polytope. Its affine dimension is a product of two centered ranks, its support function is an assignment problem, and its uniform-seam covariance is exactly a tensor product of two Gram matrices. This also gives a field-independent optimal linear comparison bank for the lost contraction.

The source chart is [THM-5041](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md). On a genuine complement line the two halves are complementary; in an arbitrary pair their opposite entries are independent. Diagonal bits affect multiplication and must be explicitly retained or fixed. The [intrinsic strong-tournament frame](https://github.com/eliottcassidy2000/math/commit/ab014b69067e413f5c763086cc79a491d05b814c) retains addresses so the marked product can be read as a raw directed two-walk count. Here the test is the opposite: remove just the middle alignment and measure precisely what can vary.

## Affine geometry and an integral basis

Let X have m columns and Y have m rows, with m≥2; outer sizes can differ. A chosen matching of the middle labels has permutation matrix P, and the product is X P Y. Under a common change of middle frame S, X→XS⁻¹ and Y→SY leave the fully matched product unchanged. Independent changes give a relative seam P. Define W={v:sum(v)=0}, and let D have columns e_i−e_m for i<m.

Over any field the affine span of the permutation matrices is I+H, where H is the space of matrices with row sums and column sums zero. In fact the following bank is an **integral affine basis**:
- the identity;
- every transposition;
- one cycle (i j m) for each i<j<m.

For integer coefficients, restriction of a matrix in H to the leading (m−1)-square is an isomorphism onto all integer matrices there; the border is forced. Use the convention that the permutation matrix in row i has its 1 at the image of i. The differences of (i m) from identity give −E_ii after restriction. The difference of (i j m) from identity, minus those of (i m) and (j m), gives E_ij; the transposition (i j) then supplies the other entry E_ji. This generates integrally, with exactly 1+(m−1)² bank members. Therefore it is a basis also in characteristics 2 or dividing m; it requires no normalization.

Since H={D Z Dᵗ}, the affine image of the products is

    XY + { (XD) Z (DᵗY) : Z arbitrary },      dimension = rank(XD) rank(DᵗY).

It is independent of the middle alignment exactly when X has identical columns or Y has identical rows. The image of the displayed bank spans it, and any bank for arbitrary inputs needs 1+(m−1)² elements to span all the possibilities. This lower bound already holds on genuine tournament complement lines for m≥3: use the almost transitive tournament with all increasing arcs except the last-to-first arc. Its adjacency determinant is ±1 because any cycle in a cycle cover must use that one backward arc, so the only cover is the increasing Hamilton cycle with its final return. Taking two such invertible matrices makes all m! products distinct and gives full affine dimension, even on legitimate lines with no diagonal bits. This counts linear comparisons and distinguishable alignments, not arithmetic multiplications.

## Assignment support function and exact Euclidean variance

Over R the possible product polytope is the image of the Birkhoff polytope under P↦XPY. For a real matrix test L on the outer ports, its support function is

    max_P ⟨L, X P Y⟩ = max_P ⟨Xᵗ L Yᵗ, P⟩,

so its geometric width in any direction is the range of a weighted perfect-matching objective. If P is chosen uniformly, write J for the all-ones middle matrix and Π=I−J/m. The mean is X J Y/m, and the centered product is XΠ P ΠY. Even m cyclic shifts give the exact mean; no fewer distinct permutation matrices, even with arbitrary real weights, can average universally to J/m because each row of their supports must cover all m columns. That universal bound remains sharp when X,Y are restricted to the invertible tournament example. In contrast the full affine span of the cyclic shifts alone has dimension at most m−1 before applying X,Y.

For centered middle vectors x,x',y,y', sampling the matrix entries of P with and without replacement gives

    E[(xᵗ P y)(x'ᵗ P y')] = (xᵗ x')(yᵗ y')/(m−1).

For the same sampled position the expectation of the y-product is (yᵗy')/m, and for two distinct positions it is −(yᵗy')/[m(m−1)]. Summing gives the formula. Thus the covariance tensor of all output cells has entries

    Cov((XPY)_ij,(XPY)_kl)
      = (XΠXᵗ)_ik (YᵗΠY)_jl /(m−1).

Its rank equals the affine dimension above. In particular the total mean squared deviation from the average is ||XΠ||_F² ||ΠY||_F²/(m−1). If part of the matching is fixed, those pairs contribute a constant; apply the same result to the unmatched ports after restricting X and Y to them. A seam with zero or one free label has no ambiguity. Checks: the displayed basis has full expected rank over F₂ for m=2,…,12; the centered second-moment identity was tested by summing 872 permutations for m=2,…,6.

## What transfers to tensor geometry, and what does not

The [November matrix multiplication manuscript, Introduction](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex) compares a triangle of shared index wires with a three-way label selecting a rank term. The [geometry companion](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/README.md) prices a shared bit on a Euclidean chart by normalized mean width. The finite assignment polytope above makes the missing identification of the middle index into a genuine convex-geometric object. Its dimension and covariance, however, are not Strassen spectral points; the bank size is not a tensor rank or an exponent. The manuscript's price argument is not being re-proved by the affine calculation.

For the proposed absolute-shtuka dictionary the transferable piece is **gluing across a shared frame and detecting what fails to descend under forgetting that frame**. Actual shtukas additionally use a bundle, Frobenius pullback and a modification at legs; no bundle or Frobenius is supplied merely by putting a permutation at a matrix seam. A next exact test is to add a genuine Frobenius-semilinear transition and see which of the centered observables are invariant under its twisted change of frame.
