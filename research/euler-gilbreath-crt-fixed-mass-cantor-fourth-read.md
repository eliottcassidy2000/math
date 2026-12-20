# A fixed-mass prime bank carries a zero-dimensional Cantor set of fourth reads

[Hadamard's fixed-mass binary construction](https://github.com/eliottcassidy2000/math/blob/63fff7270d1f4cc750f6b3d44440efe5b21b9090/research/hadamard-gilbreath-crt-sparse-tail-one-read-dichotomy.md) gives uncountably many prime banks of each sufficiently small mass m. On that explicit binary family, the [fourth-order CRT read](https://github.com/eliottcassidy2000/math/blob/1789c71223c33b5bbaf98a46da3052ac370a8c92/research/euler-gilbreath-crt-mass-marked-fourth-read.md) is a strict lexicographic embedding. Its image is a Cantor set of *upper box dimension zero*, which in particular gives Hausdorff dimension zero. This does not describe the whole fiber of all banks with mass m.

## A positive separation at each choice

At remainder t, write a>b for the weights of the first two eligible shifted primes. Both belong to (t/2,t); since their denominators are distinct even integers, a−b≥2ab≥t²/2. The fourth-read one-slot function F is analytic at zero, F(x)=24x⁴+O(x⁵), F′(x)=96x³+O(x⁴). Hence the two immediate reads differ by at least c t⁵ for some absolute c>0. After either choice the residual mass is ≤C t^(4/3), and every continuation there contributes at most C' times the fourth power of that residual: sum xᵢ⁴≤(sum xᵢ)⁴. This is O(t^(16/3)), strictly smaller in order than the first difference. Uniformly for small initial m, the entire branch taking a therefore lies above the entire branch taking b, with a gap at least (c/2)t⁵. The same comparison is valid for a general analytic read with positive leading coefficient of order k at spacing exponent α, provided k(α−1)>1.

## All scales, not only cylinder endpoints

Let α=4/3 and rescale residuals by v=C³t; then v_next≤v^α. The 2ⁿ cylinders of depth n have uniformly bounded fourth-read oscillation by

    K (C³m)^(4αⁿ),

for some fixed K. Agreement on longer prefixes therefore implies agreement to arbitrarily fine precision, and the separated branch gaps give injectivity. Compactness of the binary product gives a homeomorphism onto its image, which is perfect and totally disconnected.

For any resolution ε, take the **first** depth n for which K(C³m)^(4αⁿ)≤ε. Then n=O(log log(1/ε)), and at most 2ⁿ intervals of length ε cover the image. More precisely, the cover number is O((log(1/ε))^(log 2/log(4/3))). This proves upper box dimension zero even between the natural cylinder scales.

This combines the guarded Zeckendorf idea (a branch decision remains visible beyond the separator) with the fourth-order stencil: a common mass read forgets the entire branch, but the higher-order read separates the first unequal choice by more than all the unresolved digits can contribute. The construction is for the explicit two-choice prime-bank family; it does not decide equality between optimizing roster branches or realize consecutive prime patterns.
