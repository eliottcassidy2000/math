# Prime-power multiplication wedge: exact p-adic cusp sidebands and Euler factor

Extend the prime rational-cusp limit recently derived in the team and the uniform [half-wedge inversion defect](nemenyi-uniform-half-wedge-inversion-defect-kloosterman.md) to a fixed odd prime p with n=p^e→∞. This is the complementary regime to growing least-prime-factor Fermat numbers. There is an explicit ramified local factor, not just the prime universal constant.

Let g_n be the additive half-sign and S_e(c)=Σ_{x unit}g_n(x)g_n(cx). For every r>1,
[
\lim_{e\to\infty}\sum_{c\in U_{p^e}}|S_e(c)/\varphi(p^e)|^r
=\frac{2\zeta_{odd}(r)^2}{\zeta_{odd}(2r)}
\frac{1-p^{-r}}{1+p^{-r}}
\left(1+\frac{(p-1)p^{-r}}{1-p^{1-2r}}\right),
]
where ζ_odd(s)=(1−2^(−s))ζ(s). In particular the normalized fourth multiplication–inversion defect limit is this expression at r=4 divided by 256 (normalization by φ^4).

## Exact additive-frequency stratum decomposition

Let A_e(c)=p^(−e) Σ_{x mod p^e}g_n(x)g_n(cx) and U_e(c) be its additive Fourier correlation restricted to unit frequencies at level e. The exact frequency rescaling at p^j gives
A_e=Σ_{j=0}^{e−1}p^(−2j) U_{e−j}, with each smaller modulus function lifted to U_{p^e}.
Subtract nonunit x in physical space: S_e/p^e=A_e−p^(−1)A_{e−1}, or
[
S_e/p^e=U_e-(p-1)\sum_{j=1}^{e-1}p^{-2j}U_{e-j}.
]

Here is the limiting named structure of U_e. At a fixed reduced odd rational ratio a/b, both a,b prime to p (allow a signed integer numerator), its Fourier correlation converges to (1−p^(−2))/(ab). At a ratio with an even numerator or denominator the limit is zero. The value follows by summing the square-wave coefficients over nonzero odd common multiples with p∤k; the omitted frequency multiples of p remove exactly the p^(−2) fraction. The primitive frequency coefficient bound C/|k| gives uniform l^s norm for every s>1 and tail O(M^(1/s−1)). Multiplicative Young with s=2r/(r+1)>1 yields l^r correlation-tail control. For fixed truncation M the surviving rational directions are distinct for p^e>2M². Therefore U_e converges in the atomic l^r sense, not merely pointwise.

The tail from large j in the stratum decomposition is bounded uniformly in l^r by a constant times Σ p^(−2j+j/r): lifting level e−j to level e duplicates each coordinate p^j times. Thus first truncate j, then truncate Fourier frequencies, evaluate the finite disjoint clusters, and let both truncations tend to infinity.

## Sideband amplitudes and multiplicities

For any fixed reduced ratio a/b of odd p-units, the central coordinate c≡a/b mod p^e receives the full stratum sum. Its multiplier is 1−(p−1)Σ_{j≥1}p^−2j=p/(p+1). A sideband at distance j≥1, meaning c≡a/b mod p^(e−j) but not mod p^(e−j+1), receives multiplier −(p−1)Σ_{i≥j}p^−2i=−p^(2−2j)/(p+1). After normalization by φ(p^e), the central amplitude is exactly asymptotic to 1/(ab) and each level-j amplitude to −p^(1−2j)/(ab). There is one central site, p^j−p^(j−1) sideband sites at distance j. For any fixed finite bank of distinct rational ratios and bounded j the clusters are disjoint eventually.

Taking r-th absolute moments produces the sideband factor
[
1+\sum_{j\ge1}(p^j-p^{j-1})p^{r(1-2j)}
=1+\frac{(p-1)p^{-r}}{1-p^{1-2r}}.
]
The central ratio sum over coprime odd p-units is the prime universal factor 2ζ_odd(r)^2/ζ_odd(2r) with the p Euler factor removed, i.e. multiplied by (1−p^−r)/(1+p^−r). This proves the stated limit.

For r=4 the inversion correlation's fourth mass on this φ scale vanishes by the uniform Kloosterman bound (τ(p^e)=e+1). Correlation and convolution have identical second sums by multiplicative Parseval, and odd sums vanish by sign symmetry; the count defect is their fourth difference divided by256. Illustrative direct numerical checks for the multiplication moment Σ(S/φ)^4:
p3: e5 2.0577850285, target 2.0582262763;
p5: e5 2.0651298511, target 2.0653803598;
p7: e5 2.0622654864, target 2.0622499092.
The constants are exact formulas, not fitted.

Three archive roots: [eigenvector/Hadamard conjugate variables](https://github.com/eliottcassidy2000/math/commit/405245fb37e65e3cdb7b830ad994c61f0ec49604), [Collatz boundary rational cusp growth](https://github.com/eliottcassidy2000/math/commit/f9fbcec82a376a2f832616c40dd8575ca7007e18), [Zagier rational-cusp/CM detector](https://github.com/eliottcassidy2000/math/commit/3b9d9c9b1e46746e48cea0ccf7e3730f161270b8). This is a new fixed-prime ramified limit, not a criterion for Fermat primality.
