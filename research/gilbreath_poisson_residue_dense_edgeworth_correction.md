# The first dense correction to the unmarked Poisson residue profile

For the Poisson model curve, let Π_λ have intensity λ and let φ be the standard Gaussian density. Write F(λ)= E|Σ_(x in Π_λ) φ(x)/λ−1|/2. The first correction to its [dense normal approximation](https://github.com/eliottcassidy2000/abstract-structures/commit/3dda7c93e762faf43518791438f69883f9b6db99) is negative:
```
F(λ) = 1/(2 π^(3/4) sqrt(λ))
       · [1 + (2/3−1/sqrt(2))/(24 sqrt(π) λ) + O(λ^(-3/2))].
```
Thus the dense profile approaches its leading normal approximation from below. This expansion is for the limiting Poisson curve, not a finite-endpoint or prime error estimate. The [sparse correction](https://github.com/eliottcassidy2000/abstract-structures/commit/a41372294a77a462eca3f70cfc8e1e0605165203) comes from clipped exterior jumps instead.

## Use the absolute-moment Fourier integral

Put m_j=∫φ^j=(2π)^(-(j−1)/2)/sqrt(j), Z=(Σφ(x)−λ)/sqrt(λm_2), a=m_3/m_2^(3/2), and b=m_4/m_2². The centered Poisson characteristic function is
```
χ(t)=exp(λ∫[exp(i t φ(x)/sqrt(λm_2))−1−i t φ(x)/sqrt(λm_2)] dx).
```
On |t|≤λ^(1/12), the logarithm is −t²/2−i a t³/(6sqrt(λ))+b t⁴/(24λ)+O(|t|⁵/λ^(3/2)). Expanding the real part gives
```
Re χ(t) = exp(−t²/2) · [1+(b t⁴/24−a²t⁶/72)/λ]
          + O(exp(−t²/2) poly(|t|)/λ^(3/2)),
```
where the polynomial has no terms below degree five. The uniform cutoff ensures both the cubic phase and the quartic correction are small throughout, so the absolute remainder follows from Taylor's theorem.

For the tails use J(s)=∫(1−cos(sφ(x)))dx, giving |χ(t)|=exp(−λ J(t/sqrt(λm_2))). For sufficiently small |s|, J(s)≥c s² from 1−cos y≥c' y² on a bounded neighborhood of zero. For |s| bounded away from zero, J(s) is uniformly bounded below. Indeed its integral over x∈[1,2] is positive for every s≠0, continuous, and tends to one at infinity by changing variables to φ(x) and using the Fourier decay of a smooth density on the resulting interval. Thus the integrals of χ(t)/t² from λ^(1/12) to a small multiple of sqrt(λ), then from there to infinity, are exponentially small in λ^(1/6) and in λ, respectively. The Gaussian terms satisfy the same negligible-tail conclusion.

Now E|Z|=(2/π)∫_0^∞ (1−Re χ(t))/t² dt, by the elementary cosine integral and Tonelli. Subtract the standard normal formula first so the high-frequency difference no longer has the constant 1. The two residual Gaussian integrals have moments 2 and 4, in ratio 1:3. Consequently
```
E|Z| = sqrt(2/π) [1+(a²−b)/(24λ)+O(λ^(-3/2))].
```
Since a²=2/(3sqrt(π)), b=1/sqrt(2π), and F(λ)=sqrt(m_2/λ) E|Z|/2, the assertion follows. The sign is also a direct strict Cauchy–Schwarz inequality (m_3²<m_2 m_4). For any sufficiently smooth positive shot kernel with finite moments and the same nonlattice bound on J, that inequality gives the analogous nonpositive first correction, independently of the Gaussian integrals here. The order λ^(-1/2) correction of the standardized law is imaginary in Fourier space and does not enter the absolute moment.

## The next term (relative order λ^(-2))

For one further order let c=m_5/m_2^(5/2) and d=m_6/m_2³. In the same notation the bracket has a relative λ^(-2) term
```
B = d/240 − ac/48 − 5b²/384 + 35a²b/576 − 35a⁴/1152
  = 0.00008855632036…  for φ.
```
Once this term is included the remainder in the bracket is O(λ^(-3)). To see it, expand the logarithm through the seventh cumulant on the same small-frequency window; its odd inverse-half-power terms are purely imaginary. Expanding the real part of the exponential, only integer inverse powers survive. Its λ^(-2) polynomial is
```
−d t^6/720 + ac t^8/720 + b² t^8/1152 − a² b t^10/1728 + a⁴ t^12/31104.
```
The omitted real terms are bounded by the same Gaussian times O(λ^(-3)) times a fixed polynomial vanishing to order at least eight at zero: expand the real exponential and the cosine of the imaginary part separately. Dividing by t² and using the Gaussian moments 3,15,105,945 gives B with the negative sign from the absolute-moment integral. The previously controlled tails remain negligible. The dense correction therefore starts negative and is partially offset by the next positive term. [Independent first-coefficient calculation](https://github.com/eliottcassidy2000/math/commit/9f5219d2de287ccc2334e92994f3328edd3abd70).
