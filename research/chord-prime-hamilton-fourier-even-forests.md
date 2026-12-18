# Prime-averaged Hamilton paths see exactly the even path forests

[Euler's programmable fixed circle](./chord-fixed-circle-determinant-universality-and-fixed-prime-cap.md) gives an exact Legendre-sign subspace for the arrows as the read prime varies. Here is the corresponding exact selector for the **unmarked Hamilton count**, not just the individual arrows. Among all edge monomials, exactly the linear forests whose nontrivial components have *even* length survive in the Fourier expansion. On a fixed circle, only those surviving forests whose determinant product is a square can affect the prime-averaged count. This turns an arithmetic collision into a specific condition on its shape.

## Signed forest expansion

Order the m vertices. Write X_e=+1 if edge e follows increasing order and −1 otherwise. For a directed ordering of the vertices, the indicator that it is a Hamilton path is the product over its m−1 consecutive pairs of (1±X_e)/2, where the sign records their chosen direction relative to the order. Sum over all vertex orderings and expand.

An edge set F can occur only if it is a linear forest, since all its edges must be adjacencies in one permutation. Conversely each of its path components appears as one contiguous block, ordered in either direction. If any nontrivial component has odd length, reversing just that block negates the selected monomial and preserves the rest of this coefficient, so it cancels. Otherwise define σ(F) as the product of the signs along the components in any orientation; the product is independent of reversal. With e=|F| and c the number of nontrivial path components, the coefficient is then exactly

    2^(-(m−1)) σ(F)·2^c (m−e)!.

There are m−e objects after contracting the components, and two choices of direction for each. The empty coefficient is m!/2^(m−1). Magnetic triangle data, for example, do not enter as a cubic Fourier monomial; a two-edge directed turn can enter, but two disjoint single edges cancel.

## What the read primes average

For points in real angle order on one fixed circle, let D_e>0 be the named determinant. At each nonexceptional prime q≡3 mod 4, take X_e=(D_e|q). Euler's reciprocity-and-CRT argument gives the full binary image of the determinant squareclasses. It is also *uniform in natural density among those primes*: by the prime number theorem in the finitely many reduced progressions, the prime-factor character values have equal-density independent signs after conditioning on q≡3 mod 4 (the factor 2 uses the two possible classes mod 8). Equivalently, the average of a forest monomial is 1 if its D-product is a square and 0 otherwise. Thus the displayed forest coefficients give the exact prime-averaged Hamilton count for **any** fixed marked circle, without having to list its tournament classes. If a read rule also forces a congruence class, use the corresponding affine character bank; a surviving character may then contribute −1 rather than +1.

For example at radius 65 the only nontrivial squareclass relation is between the two edges from vertices 1 and 2 into vertex 4 (indices starting at 1, namely 1–4 and 2–4). They are one even path component with σ=−1, not two disjoint edges. Thus the mean is 3−1/2=5/2. In the 32 equally dense sign patterns the counts 1, 3, 5 occur with relative frequencies 16, 8, 8 respectively. The same relation between two disjoint edges would have made no change to the mean.

## Universal circles: exact relative variance

If the circle has full squareclass rank, all edge signs are independent. Parseval gives the relative variance of H after prime averaging:

    Var(H)/(E H)^2 =
      Σ_(r>=1) Σ_(1<=c<=r, 2r+c<=m)
      binom(r−1,c−1) 2^c (m)_(2r+c) / [c! (m)_(2r)^2].

Here (m)_j is the falling factorial. For a forest with 2r edges and c nontrivial paths, choose the ordered even lengths by a composition of r, order and place the 2r+c involved vertices, and divide by 2^c c! for directions and component order. Squaring the normalized Fourier coefficient gives the stated expression. The r=1 term is 2(m−2)/(m(m−1)); the rest contribute O(m^-2). Indeed (m)_(2r)≥(m/e)^(2r) by the geometric mean of the largest 2r factors and log(m!)≥m log m−m; also (m)_(2r+c)/(m)_(2r)≤m^c. Sum over c and use c≤r to bound the r-th contribution by (4e²/m)^r. Thus the relative variance is 2/m+O(m^-2). Full programmability of each tournament does not imply uniformity of Hamilton **totals**; the prime sample is concentrated around its mean as m grows.

This uses the prime-number theorem in fixed reduced progressions only for density, not for a bound when the circle radius or m varies with q. The [fixed-circle universality proof](./chord-fixed-circle-determinant-universality-and-fixed-prime-cap.md), the [first-shell hook interaction](./chord-arc-chan-pak-two-cell-exchange-consecutive-odd-pairs.md), and the [signed two-seam expansion](https://github.com/eliottcassidy2000/abstract-structures/blob/98d348751e1af2dda8af47808677765b32e2b40c/abstract-concepts/chord-two-seam-signed-block-compiler.md) preserve different report types. The even-component rule here concerns a uniform Fourier basis before fixing the character bank. It does not supply a tournament for a missing Chan–Pak number.
