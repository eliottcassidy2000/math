# Resonant Huffman rounding: attainable shifts and quantitative detuning

Combine [Hardy's conditioned-binomial limit](https://github.com/eliottcassidy2000/math/blob/7a34eed17c0216fea89a886653446a40d479ba3d/research/hardy-gilbreath-growing-count-congruence-phase-lock.md) with [the exact Kraft functional](https://github.com/eliottcassidy2000/math/blob/f2a657a0af68b0a678cca7c116df0e553849d6cf/research/erdos-1440-huffman-phase-limit-general-functional.md). In the complete-resonance sequence h along continued-fraction denominators with m=h³, **every shift of the wrapped Gaussian-square phase is attainable** by choosing the count congruence, for any fixed 0<p<1. The attainable redundancy limits form an interval; the numerical range is roughly **0.01860 to 0.04296 bits**. Separately, large finite detuning drives the full shift family back toward the diffuse constant with an exact Gaussian exponent and a leading sinusoid.

## All shifts occur, not merely an abstract phase scan

Let β=log₂(3/2), and let σ be the binomial standard deviation. The phase offset in Hardy's theorem is βb+log₂(σ/h)+(1/2)log₂(2π), where b is the member of the chosen residue class nearest mp. As the residue ranges over all h choices, b ranges over h consecutive integers (ties can be settled consistently). The largest gap of {βb} on the circle tends to zero as h→∞: for every ε>0 a sufficiently long initial orbit of the irrational rotation is ε-dense, and translating this initial orbit does not affect that property. Hence the congruence can be chosen to make the offset approach any preset θ. In the m=h³ construction the detuning c tends to zero independently of that choice. The limiting rounding functional is continuous in θ, so the extrema and every intermediate value of the simple phase scan are actual subsequential constants across such conditioned-binomial sources.

## Fourier expression and error controls

Use natural L=ln 2, w_k=2πk,
```
g(v)=2^v−v (periodic),             b(u)=u−2^u,
g_0=1/L−1/2,
g_k=L/[i w_k (L−i w_k)]  (k≠0).
a_k(c)=g_k (1−i w_k/L)^(-1/2) exp(−w_k² c²/[2(1−i w_k/L)]).
R_c(θ)=max_{0≤u≤1} [ b(u)+g_0+2 Re Σ_{k≥1} a_k(c)e^(i w_k(θ+u)) ].
```
Integration on [0,1] gives g_k by parts; completing the square in the real Gaussian integral gives the second factor. Absolute convergence allows termwise convolution. The numerical phase range at c=0 uses 256 positive frequencies and an 8192-point circle for each of θ and u. The truncated grid extrema were 0.0185991331 and 0.0429622665; at θ=0 the grid value was 0.0229448903. The omitted Fourier tail is ≤(4/3)(L/(2π))^(3/2)/(2π)·K^(-3/2) <0.00000190. Both g and b are Lipschitz on their circles with constant 2L−1, hence the u grid costs at most (2L−1)/8192 and the θ grid another (2L−1)/(2·8192). These are analytic truncation/mesh controls; the decimal grid evaluations used ordinary floating-point arithmetic. Maximum across shifts also separates exactly into max b + max convoluted g.

A simple replay evaluates A[j] on the circle and, for each shift index j, takes the maximum over u-index k of b[k]+A[(j+k) mod N]. No sampling of a positive Collatz orbit or a prime tape enters this computation.

## The large-detuning envelope

Set A_k=w_k²/[2(1+(w_k/L)²)]; these are strictly increasing in k. Then |a_k(c)|=|g_k|·|1−i w_k/L|^(−1/2) exp(−A_k c²). Summing k≥2 gives O(exp(−A_2 c²)), including uniformly in θ. The full oscillatory part is Lipschitz in u with constant O(exp(−A_1 c²)), because Σ k^(-3/2) converges. The unique maximizer of b is u*=log₂(1/L), and b''≤−L². Adding a perturbation of Lipschitz constant ε changes the maximal value relative to evaluating the perturbation at u* by at most ε²/(2L²): compare the quadratic loss of b against ε times the displacement. Consequently, uniformly in θ,
```
R_c(θ)=R_uniform
       + 2 Re[a_1(c)e^(2πi(θ+u*))]
       + O(exp(−A_2 c²)+exp(−2A_1 c²)).
```
The difference between maximal and minimal shift surcharges is therefore asymptotic to 4|a_1(c)|. The wobble does not merely vanish: it has sharp Gaussian rate within this wrapped phase family. This is a limit of the explicit phase functional; no claim about which large-detuning parameters occur along a specified integer sequence of moduli is needed.

## Archive pointers

The [exact/noisy trace atlas](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) motivated keeping the phase mark through rounding. The [older endpoint phase and scale obstruction](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/01-canon/theorems/THM-2174-endpoint-phase-scale-obstruction.md) likewise separates phase shifts from a scalar cost; here one can choose every offset and calculate the cost. The [rational phase pulse bank](https://github.com/eliottcassidy2000/math/blob/9ed8b456e8a7ab5f23a3651018e7cbedb4f1ce25/research/cauchy-plateau-pulse-bank-intrinsic-metric-factors.md) uses Fourier decay to isolate what survives local shifts; the first mode here gives the exact detuning envelope. Nemenyi independently reported the same c=0 mesh estimates. This note adds shift attainability and the uniform first-order detuning law; neither concerns the true distribution of prime-gap windows.
