# A joint window with the full Gamma-scale Pell bank error

The [Gamma-limit optimum](riemann-pell-phase-bank-gamma-limit-exponential-rate.md) and [discrete Fourier error estimates](gauss-erdos367-pell-phase-bank-varying-deficit-upper-bound.md) combine to price a joint window **including the polynomial scale at the logarithmic edge**. Write h=−log r, use tube exponent κ≥0, and set c=π²/(ν log b₀). Then the optimal positive M-arm error remains
```
Θ(M^(κ−3/2) exp(−cM))
```
uniformly as M→∞ under either sufficient condition
```
h ≤ C₀ M^(κ−1/2) exp(−cM)       if κ>0,
h ≤ C₀ M^(−3/2) exp(−cM)        if κ=0.
```
Here C₀ is any fixed constant and the comparison constants may depend on it and on the fixed kernel parameters. This extends the [earlier sufficient window](https://github.com/eliottcassidy2000/math/blob/1f756c6eaf38208203c56abb2222ef810cb4c71e/research/euclid-erdos367-pell-phase-bank-gamma-crossover.md) with a fixed relative gap below log(1/h)/c. It is not a sharp location of the full transition.

**Upper bound.** Center the discrete Γ-approximation as before. The equally spaced bank keeps only multiples k=jM. Sum the exact Stirling envelope of the Gamma coefficients after multiplying by the Pell transfer: this gives O(M^(κ−3/2) exp(−cM)), without weakening c. For κ>0 the error of a centered discrete coefficient is O(min(1,[h(1+k)]^σ)) with σ>1 by the trapezoid proof. Summing this against O((jM)^−2) gives O(h/M), which lies on the claimed scale. For κ=0 the error is O(min(1,h(1+k))); the analogous sum gives O((h/M)(1+log(1/(hM)))) in the stated range. This is O(M^(−3/2)exp(−cM)): the function h(1+log(1/(hM))) increases with h there, so one may evaluate it at the upper endpoint of the window.

**Lower bound.** For 1≤k≤M the limiting transform before the Pell transfer has magnitude at least c₁ M^(κ+1/2) exp(−cM) by Stirling and nonvanishing. For κ>0 the largest discrete transform error over this range is O((hM)^σ)=o(M^(κ+1/2)exp(−cM)) using σ>1 and the window. For κ=0 it is O(hM)=o(M^(1/2)exp(−cM)). Hence every coefficient through M individually retains at least half its Gamma magnitude once M is large. Apply the singular Toeplitz row-sum argument through M to these *actual* discrete transfer coefficients: the sum of their reciprocals is still O(M^(3/2−κ) exp(cM)), forcing the matching lower bound.

The separate tasks matter: only the first M frequencies are needed for the lower bound, whereas the equally spaced upper bound samples all multiples of M. A whole-profile approximation before convolution loses that difference. This is for the marked phase-bank model, not a simultaneous finite-label theorem or a result about unrestricted Erdős #367.
