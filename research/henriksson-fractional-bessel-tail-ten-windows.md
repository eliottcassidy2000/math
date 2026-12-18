# Ten matched prime windows and a fractional Bessel tail at degree 25

This is a delta to [Hadamard's nine-window Henriksson adaptation](https://github.com/eliottcassidy2000/math/blob/aabc9b50d27fba11d27bb4e81d6feb749dc037f5/research/henriksson-degree-25-move-zero-centers-up-to-ten-elevenths.md). With the same completion, divisor bounds and unit-circle local factors, the argument's real-part range extends to

    1/2 < c < h_* = (18+2 sqrt(6))/25 = 0.9159591794... .

We use one more window but do not integrate its tenth derivative estimate on the entire radial ray. This is an extension of the analytic derivation for review, not independent verification of the source manuscript, a zero-free boundary, or a claim about Dirichlet GRH.

## Piecewise absolute kernel estimate

Use the same notation d=25, U=25 beta, x=(Lr)^25, R=L^(-1/2), and replace the q=9 interpolation with q=10 windows, retaining the narrow first window and all other spacings. Choose window exponent h slightly above beta and write delta=x^(-(1-h)). The same Lagrange argument yields total variation ≤2, exact moments through degree nine, and the same single-prime coefficient estimate with exponent h.

For r≥R all interpolation radii v are comparable to r. With z=ru, the pointwise difference of the Bessel kernels satisfies

    |Omega_25(ru) - D_r[Omega_25(vu)]|
      <= C min((delta z)^10,1) (1+z)^(-12).

The first estimate is Taylor's theorem and the tenth derivative bound; the second follows from bounded variation and decay of the untranslated kernel. For 13<U<23 the absolute weighted integral after rescaling is O(r^(U-25) delta^(U-13)). Indeed use the tenth-order bound on z<1, then delta^10 integral_1^(1/delta) z^(22-U) dz, and the zeroth-order bound on the tail, integral_(1/delta)^infty z^(12-U) dz. Both large pieces are O(delta^(U-13)), with antiderivative exponent 23-U for the middle integral. This avoids asking for the absolute tenth derivative to be integrable. Below R the old zeroth-order bound is unchanged.

Consequently K is small as before if

    2 beta - 1 < (1-h)(25 beta - 13).

To fit a fixed c<h_*, choose max(c,22/25)<beta<h_* sufficiently close to h_*. At h=beta the inequality is 25 beta²-36 beta+12<0, whose upper root is h_*. Open slack allows beta<h<h_* or h slightly above h_*, and U<23 holds. These exponents leave the pointwise correction O(p^(beta-h) log p) tending to zero. Each fixed prime window has the required counts by the [short-interval PNT](https://annals.math.princeton.edu/2026/203-2/p06); no assumption about prime positions inside a window is needed.

## Rest of the argument

Once the absolute norm bound holds, the Gaussian reciprocity and polynomial Euler-factor contraction are unchanged; the extra window only changes fixed constants, and the total variation stays at most two. For the split Mellin estimate the tenth derivative is bounded by r^(-25 sigma-10) on the same fixed rectangle. This is a different integral from the Bessel kernel tail: Taylor there gives the *whole* factor x^(-10(1-h)). Since 10 > U-13, the contraction inequality implies 10(1-h)>2 beta-1>beta-sigma for sigma>1/2 and beta>1/2. Therefore the exponent in that Mellin remainder is negative. The reflected term in the nine-window derivation depends only on c and sigma and remains power-small at sigma=c: its larger exponent at sigma=c, after dividing by 25, is at most (2/3)(1-2c)<0. The remaining split-Mellin and Rouché estimates carry over with a suitably narrow rectangle. This places the proposed zeros near c+2 pi i j/log X in the same degree 25.

The transfer is from the archive's [finite moment registers](https://github.com/eliottcassidy2000/abstract-structures/commit/b533fbf5fddd2ad742ccfc4c4379a988943ea64d): use the fine cancellation report only up to the wavelength where it resolves the marks, and fall back to plain absolute amplitude past that scale. Here the effective tail gain (25 beta-13) is a fractional exponent, not the integer count of reproduced moments.
