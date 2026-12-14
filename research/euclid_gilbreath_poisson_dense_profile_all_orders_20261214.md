# Dense Gaussian Poisson profile: two corrections and a differentiable expansion

Let φ(u)=(2π)^(-1/2) exp(−u²/2). A rate-κ Poisson process Π on the real line gives Y_κ=Σ_(u∈Π) φ(u) and F(κ)=E|Y_κ/κ−1|/2. This is the limiting unmarked crossover in the independent-retention model; it is not a uniform finite-rank estimate, nor a statement about actual primes.

Input: [Shannon's crossover and exact slope](https://github.com/eliottcassidy2000/math/commit/e61fd071c5c4d3d18bb7a316f49ed9e556f3cc0b), [Lagrange's sparse correction](https://github.com/eliottcassidy2000/math/commit/62dcde80d7124d90276edf1d6e3b54eb3432fbee), and [Hadamard's simultaneous first dense coefficient](https://github.com/eliottcassidy2000/math/commit/9f5219d2de287ccc2334e92994f3328edd3abd70). The distinct results below are the second dense coefficient, the explicit all-order rule, and remainder control for differentiation.

Put K=1/(2π^(3/4)). The first two dense corrections are
```
F(κ) = K κ^(-1/2) (1 + a/κ + b/κ² + O(κ^-3)),
a = (2/3−1/√2)/(24√π)                          = −0.0009506621404…,
b = [1/(240√3)−1/(24√15)−5/768+35/(864√2)−35/2592]/π
                                                = +0.00008855632036… .
```
The expansion is differentiable to this precision:
```
F'(κ) = −(K/2) κ^(-3/2) (1 + 3a/κ + 5b/κ² + O(κ^-3)).
```
In particular the normal approximation overestimates F to first correction; its slope has an even larger relative first correction.

## Coefficients at every order

Write I_r=∫φ^r=(2π)^(-(r−1)/2)/√r, c_r=I_r/I_2^(r/2)=√(2/r) π^((2−r)/4). Let h=κ^(-1/2) and Z_h=(Y_κ−κ)/√(κ I_2). The characteristic function is exp(L(h,t)), with
```
L(h,t) = h^(-2) ∫ [exp(i h t φ/√I_2)−1−i h t φ/√I_2] du
       = −t²/2 + Σ_(r≥3) (it)^r c_r h^(r−2)/r!.
```
Use E|Z_h|=(2/π)∫_0^∞[1−Re exp(L(h,t))]dt/t². This follows by integrating the pointwise cosine representation of |x| using Tonelli. Since L(−h,t) is the conjugate, the real part and absolute moment use even powers h. In the expansion F(κ)/(K κ^(-1/2)), the coefficient of κ^(-m), m≥1, is
```
−Σ (-1)^(P/2) (P−3)!! · Π_(r≥3) (c_r/r!)^{n_r}/n_r!,
Σ_(r≥3)(r−2)n_r=2m,  P=Σ_(r≥3)r n_r.
```
All tuples are nonnegative integers, and P is even. The double factorial records the Gaussian integral of t^(P−2) divided by ∫_0^∞exp(−t²/2)dt. In particular the second coefficient first has the form
```
b = c_6/240 − c_3c_5/48 − 5c_4²/384 + 35c_3²c_4/576 − 35c_3⁴/1152,
```
which simplifies to the displayed radical expression.

## Remainders, including the slope

Near the origin in h, the expression for L has a removable singularity; a Taylor remainder for the inner exponential gives
```
L(h,t)=−t²∫_0^1 (1−v)∫ φ(u)²/I_2 · exp(i v h t φ(u)/√I_2) du dv .
```
When |ht|≤η small, Re L≤−c t² and each h-derivative of L of fixed order j is O_j(t^(j+2)). For t≤|h|^(-1/8), Taylor expansion of Re exp(L) through degree 2m+1 in h gives an integrable remainder O_m(h^(2m+2)) after division by t²: the differentiated exponential is exp(−c t²) times a polynomial in t, vanishing to at least second order at t=0 for the remainder. Expanding the h-derivative in the same way gives an integrated O_m(h^(2m+1)) derivative remainder. For |h|^(-1/8)≤t≤η/|h|, Gaussian decay absorbs every polynomial. The 1 in the absolute-moment integral is independent of h; equivalently perform these tail bounds on the difference from the Gaussian characteristic function.

For the remote tail set J(s)=∫(1−cos(sφ(u)))du. It is continuous and strictly positive away from s=0. Moreover J(s)≥c√log|s| for large |s|: retain the interval u in [1,√log|s|]. On it the magnitude of the derivative of the phase sφ(u) is monotone and at least a constant times √(|s|log|s|). Integrating by parts bounds its cosine integral by the reciprocal of that lower bound, while the interval length is of order √log|s|. Thus |exp L| = exp(−J(ht/√I_2)/h²) has negligible integrated tail at t≥η/|h|. For differentiation, |∂_h L|≤C t/h² follows from |exp(iu)−1|≤2 and |exp(iu)−1−iu|≤C|u|. The derivative tail is bounded by a constant times h^(-2)∫_η^∞exp(−J(s/√I_2)/h²)ds/s, which is exponentially small: on the remote tail put v=√log s. These estimates justify differentiation at every h>0 and transfer the Taylor remainder to its derivative. Differentiating κ^(-1/2) times the expansion in h gives the slope formula.

A numerical characteristic-integral check, subtracting the Gaussian before integrating, gives κ²[F/(K κ^(-1/2))−1−a/κ] ≈ 0.0000890715, 0.0000887636, 0.0000886083, 0.0000885693 at κ=10,25,100,400. Those are checks of the coefficients, not the proof of the remainder.
