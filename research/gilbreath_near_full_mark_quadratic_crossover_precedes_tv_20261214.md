# Rare wheel deletions change variance long before they change TV

Use the [growing-core near-full-mark crossover](https://github.com/eliottcassidy2000/math/commit/ad8b1b8f826f71d8ecc0135da2703d2f545cf6d5), the [Poisson profile](https://github.com/eliottcassidy2000/math/commit/860a74496b3bdf8e86293460391da9f43ba5773b), and the old [metagraph variance inventory](https://github.com/eliottcassidy2000/math/blob/849ebd1dc35d97118796a04959fdac7afea4281c/01-canon/theorems/THM-589-metagraph-H-variance-closed-form-nud-succession.md) as a comparison for retaining separate variance terms. The TV crossover is not the variance crossover, even when the residual CRT core grows.

Let odd squarefree W be the retained core, d=φ_Euler(W), a the lattice spacing, A=aW its period, and b=A/d the effective spacing between eligible sites. Put
```
       w = exp(−2π²/A²)/d,    e = deletion probability,
       η = 1−e,               m_j = ∫φ(x)^j dx.
```
Use a uniform phase U mod A and independent Bernoulli(η) masks ξ_j on eligible integers j. The normalized likelihood ratio is Z=(b/η)∑_(gcd(j,W)=1) ξ_j φ(aj+U). Its exact variance is
```
 Var Z = ∑_(k≠0) |c_W(k)|² exp(−4π² k²/A²)/d²
         + b(e/η) m_2 .
```
The two terms are the random phase of the untouched wheel and the conditional deletion variance, respectively. In particular if A→0 and e→0, then Var Z ∼ 2w² + b e m_2. Equal-order contributions already occur at e≈w²/b, whereas the first TV crossover is at e≈w. Since w/b→0, the quadratic crossover is strictly earlier by a diverging factor.

## Proof of the identity and uniformity

Write G(U)=E[Z|U]=b∑φ(aj+U). The coefficient of exp(2πikU/A) is c_W(k) exp(−2π² k²/A²)/d by integrating one full period, applying the Gaussian Fourier transform, and summing the eligible phases. Its constant coefficient is 1. Parseval gives the phase variance. Conditional independence gives Var(Z|U)=b²(e/η)∑φ(aj+U)². For any integrable f, averaging b∑f(aj+U) over a full period gives ∫f; this gives the second term. The cross term is zero by conditioning. Uniformity of the first harmonic follows from |c_W(k)|≤|k| and |c_W(1)|=1, so higher harmonics contribute o(w²) even for growing W. Also w/b=exp(−2π²/A²)/A→0.

More generally, the **expected conditional** cumulant of order j≥2 is b^(j−1) κ_j(Bernoulli(η)) m_j/η^j. This is not the unconditional cumulant, because phase and conditional variance can interact. For example
```
 κ_3(Z) = κ_3(G) + b² e(1−2η) m_3/η²
       + 3 b(e/η) m_2 ∑_(k≠0) |c_W(k)|² exp(−3π² k²/A²)/d² .
```
The last term comes from 3 Cov(G,Var(Z|U)): the Fourier transform of φ²/m_2 is exp(−π² frequency²) in the same convention.

## Same weak limit, different variance

Suppose e b/w²→τ in (0,∞). Then e/w→0, and
```
    (Z−1)/w ⇒ 2 cos(2πU0),    U0 uniform mod 1;
    Var[(Z−1)/w] → 2 + τ m_2 .
```
In particular the rescaled variance does not converge to the variance of its limiting law, although the first absolute moments do. Indeed if D=(b/η)∑(1−ξ_j) φ(aj+U), then Z=G/η−D and E D=e/η. Consequently E|Z−G|≤2e/η=o(w). Uniform Fourier control gives (G−1)/w=2μ(W)cos(2πU/A)+o(1); the sign is immaterial. This proves the weak and first-moment statements; the exact variance identity proves the extra τm_2. The deletion square contribution sits in rare large deviations that are invisible to the leading TV. In fact TV/w→2/π in this regime, as it would with zero deletion. All of this is for the independently thinned limiting lattice, not an estimate for finite endpoints or actual primes.
