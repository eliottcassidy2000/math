# Continuous positive windows: exact notch budget and Legendre limit

The [discrete notch projection](https://github.com/eliottcassidy2000/math/blob/73c0a7a37b12587c6da871649c45ad6df09f04c7/research/gauss-bsd-positive-band-exact-frequency-notches.md) and [discrete clustered Gram law](https://github.com/eliottcassidy2000/math/blob/bebb587d882d371abf956e75ebd3fe5ceea4ff1a/research/riemann-bsd-clustered-notches-discrete-gram-law.md) have a continuum counterpart with a closed Legendre constant. This is a design result for prescribed frequencies, not a claim that any elliptic zeros have those frequencies.

Take continuous, even, real h supported on [−1,1], with H(ξ)=∫h(x)e^(−iξx) dx≥0, H(0)=1, and notches H(±ω_j)=0 for r distinct positive frequencies. On I=[−1/2,1/2] put V=span{cos(ω_j t):1≤j≤r}, and let q=1−Proj_V 1. Then
```
 minimum h(0) = 1/||q||²,
 unique optimal h = g * reverse(g), with g=q/||q||² on I.
```
For radius L and unit area, scale the frequencies to Lω_j and divide the resulting unit-radius height by L.

**Why this covers all continuous windows.** The [step spectral factors of the sampled windows](https://github.com/eliottcassidy2000/math/blob/70b21e2d5ba97c1e355d7457718ddd6eb182c637/research/euclid-bsd-positive-window-continuous-guard-stability.md#exact-leading-stability-coefficient-1pi) are all supported on I after translation, and have squared norms h(0). Take a weakly convergent subsequence in L²(I). The Fourier integrals of the factors converge at every real frequency, and their squared moduli converge to H because the autocorrelations converge uniformly to h. Thus the weak limit is a factor of h by Fourier uniqueness, and h(0) is its squared norm. Notches say the factor is orthogonal to the complex exponential tests at ±ω_j. Sines are odd, so the orthogonal projection of 1 off all tests is exactly q. Cauchy–Schwarz with |∫g|²=1 gives the bound. Equality characterizes g up to a constant phase, which cancels in the correlation.

**Clustered limit.** Fix positive distinct λ_j and set ω_j=ε λ_j. Write B=binom(4r,2r). As ε→0,
```
 min h(0) = ((2r)!² B² (4r+1) / ∏λ_j⁴) ε^(−4r) (1+O(ε²)).
```
For one pair at ±ε the coefficient is 720. For ±ε and ±2ε it is 1,587,600. These coefficients use the unit continuous radius rather than the number of discrete taps.

To see this, divide differences in z=λ² in the functions cos(ε√z t), including the interpolation node z=0. Divided differences on the r nonzero nodes, after dividing their k-th terms by ε^(2k), give a basis converging at order O(ε²) to 1,t²,…,t^(2r−2), respectively, up to nonzero constants. The interpolation remainder at zero has leading term ε^(2r)(∏λ_j²)t^(2r)/(2r)!, uniformly on I. Projecting the remainder off the nonzero-node span therefore leaves that coefficient times the monic Legendre polynomial P_(2r)(2t)/B, to relative order O(ε²) in L². Its squared norm is 1/[(4r+1)B²], giving the stated constant. The normalized optimal factor tends to √(4r+1) P_(2r)(2t); the height-normalized optimizer tends uniformly to its autocorrelation. This preserves the entire limiting shape, not only the cost exponent.

The divided-difference step is the same operation used in the [integral Hasse-jet comparison](https://github.com/eliottcassidy2000/math/blob/51d9d9b314aec7ab739b1f5abe49bec426c06c0b/research/euclid-bsd-support-collision-and-missing-triple.md#confluent-extension-the-same-identity-for-integral-jets): remove the factors caused by coalescence before interpreting the surviving direction. Here it is a Legendre mode; there it is a weighted divisor class.
