# Half the pointwise sampling constant for the one-sided RH test

[Gauss's envelope-only lower bound](https://github.com/eliottcassidy2000/math/commit/a77ff314444ff10fbfdedf8338a0bd81f792fa64) pins pointwise block reconstruction at (1/(πa)+o(1))Y log Y samples for the smoother E_a(t)=exp(−2 cosh(at)). Integration, rather than pointwise recovery, cuts this constant in half. The weights are nonnegative at all retained knots, so the [one-sided Laplace principle](https://github.com/eliottcassidy2000/math/blob/41be44fa579e66a3c07227e43b3b48930c592b12/05-knowledge/results/shannon_one_sided_rh_gauss_legendre_log_knots_20261211.md) still applies. This proves an equivalent sampling criterion, not the inequality on the samples.

Use dyadic Y, set
```
 v(Y)=Y/log Y,  T=a^(-1)log(100Y),  Ω=T+20 sqrt(log Y),
 h=2π/Ω,  D=20Y/sqrt(log Y),
 w_Y(x)=Φ((x−Y)/sqrt(v(Y)))−Φ((x−2Y)/sqrt(v(2Y))),
```
where Φ is the standard Gaussian CDF. Keep the x=kh≥0 in [Y−D,2Y+D] with weight h w_Y(x). These are
```
 (1/(2πa)+o(1)) Y log Y
```
knots per block. Taking a=π gives 1/(2π²), compared with 1/π² for pointwise recovery. The same constant is a lower bound for exponentially accurate integration of a soft block in the full Fourier-envelope class, even with unrestricted reconstruction. Neither constant is a lower bound for arbitrary arithmetic strategies.

## Why the windows are positive and exhaust the transform

For x≥0, (x−Y)/sqrt(v(Y)) decreases with Y for Y>e: both 1/sqrt(v(Y)) decreases and Y/sqrt(v(Y)) increases. Thus every w_Y(x)≥0 there and these windows telescope over dyadic Y to Φ((x−Y₀)/sqrt(v(Y₀))). Its defect from 1 decays as a Gaussian for x→+∞. The negative-x pieces of their full-line integrals are O_R(exp(−cY log Y)) against exp(sx), uniformly on |s|≤R. So using full-line window integrals in place of ∫₀∞ K(x) exp(sx) dx changes the initial expression only by a function that extends holomorphically to every finite s.

## Integration has only one effective alias edge

For angular Fourier convention exp(−iωx), integration by parts gives the exact entire transform
```
 ŵ_Y(z)=[exp(−iYz−v(Y)z²/2)−exp(−2iYz−v(2Y)z²/2)]/(iz).
```
The z=0 value is removable. For any f with |f̂|≤E_a, truncate its inverse transform to |t|≤T. The omitted supremum is O_a(e^(−100Y)); it remains exponentially negligible both under the window integral and its sampled sum against exp(sx), locally uniformly for Re s<1. The same holds if the envelope is multiplied by a fixed polynomial, as for the single reciprocal zeta multiplier.

Apply [Poisson summation](https://dlmf.nist.gov/1.8#iv) on hZ to w_Y(x) exp(sx) f_T(x). The integral is the zero alias. Each nonzero alias is an integral of f̂(t) ŵ_Y(ℓΩ−t+i s), |t|≤T. For s on a fixed compact subset of Re s<1, the smallest |Re(ℓΩ−t+i s)| is at least 19 sqrt(log Y) for large Y. The Gaussian factor is then ≤exp(−(361/2)Y), apart from exp(O_s(v(2Y))) and the harmless drift exp(2Y max(Re s,0)). Summing over ℓ gives exp(−cY), with c>1, since further aliases increase the gap by at least Ω. Finally discard nodes outside the padded positive interval: the Gaussian window tails give another exp(−cY) bound with c>1, by D²/v(2Y)≥200Y and elementary Gaussian integration (or its grid sum). Polynomial factors in Y do not change these bounds. Consequently the integrated positive-grid sum and the original positive-half Laplace transform differ by a holomorphic function for Re s<1.

Taking f as the doubly exponentially smoothed ζ phase or reciprocal, the original meromorphic continuation and the real-axis nonvanishing hold just as in the Gauss–Legendre construction. A one-sided bound e^(−b x), b<1/2, on these knots gives a positive discrete Laplace measure after adding the proposed bound. Landau's real-axis obstruction to an earlier abscissa excludes any phase pole below b. Conversely RH gives the node bounds by the same contour shifts. Only an integrated comparison is needed, not reconstruction of f(x), which is why Ω need only exceed T, not 2T.

## Envelope-only lower bound for integration

Given N arbitrary nodes, find a nonzero real trigonometric polynomial P of period Y and degree r=ceil(N/2) vanishing at those nodes (the dimension is 2r+1>N). Normalize its Fourier coefficients to squared sum 1. With ψ(x)=sin(π(x−3Y/2)/Y)/(π(x−3Y/2)/Y), set g=P²ψ². This is nonnegative and vanishes at all nodes. On [Y,2Y], ψ²≥4/π², P² has integral Y, and w_Y≥1/3 for large Y. The negative-x contribution to the soft-block integral is exponentially negligible. Thus both the hard-block integral of g and the soft-block integral are ≫Y.

The transform of g is supported on |t|≤(4r+2)π/Y and has supremum at most ||g||₁≤Y(2r+1), by Cauchy–Schwarz on the coefficients and ∫ψ²=Y. Scale g by E_a((4r+2)π/Y)/(Y(2r+1)). It now lies in the exact envelope class. For N≤(1/(2πa)−ε)Y log Y its integral is exp(−o(Y)) or larger, even though every sample is zero. Comparing with the zero function proves that no algorithm from those values can attain fixed exponential accuracy. The same obstruction follows for a real nonnegative input class.
