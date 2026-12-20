# The weighted tangent tail has one zero per eventual cell
In the [Gaussian optimizer atlas](https://github.com/eliottcassidy2000/math/blob/7eacf77f5fc91974aa751a60448e2b14f2f3dfd6/research/euler-gilbreath-deficit-global-phase-atlas.md), let Δ be the lane gain, G the optimized gain, s the tangent mean, and A=−sΔ″(s)>0. For fixed p>0 write T(D)=∫_(D,∞) U^(−p) dG′(U), excluding the endpoint atom.
 
**Result.** Each sufficiently large cell [sk,s(k+1)] contains exactly one zero D_k, strictly before its active-count switch. In cell-width units its displacement has only odd inverse powers to all asymptotic orders:
 
    D_k/s−k = R/k + (Q−(3η−p)R²/2)/k³ + O_p(k^−5)
    R = p(p+1)/(24(p+2)),  η = sΔ‴(s)/(3Δ″(s)),
    Q = p(p+1)/2 · [B_p/(p+4) − (p+3)/288],
 
where B_p is from [Kaczynski’s fourth-order formula](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md).
 
**Proof.** Complete-cell positive kernels give T<0 at tangents because the power weight is strictly convex. Between atoms T is strictly increasing: its derivative is −D^(−p)Δ″(D/j)/j on the active branch j, and Δ″<0 near s. On the first branch put y=(D−sk)/(sk). Exactly,
 
    T(D)−T(sk) = A s^(−p) k^(−p) J(y),
    J(y) = ∫_0^y (1+t)^(−p) Δ″(s(1+t))/Δ″(s) dt.
 
The quarter-cell point lies before the switch for large k and yields J(1/(4k))∼1/(4k), larger than the rescaled tangent deficit ∼R/k². Thus there is a unique first-branch zero. After the switch T increases up to a negative next tangent, so it has no second zero (and its right-hand value at the switch is negative).
 
Invert J near zero, where J′(0)=1. The input −T(sk)/(A s^(−p)k^(−p)) has only even inverse powers, starting R/k²+Q/k⁴, by [Euler’s reflection proof](https://github.com/eliottcassidy2000/math/blob/fd7c4c528499a129b12154883298cc880f7e6c88/research/euler-gilbreath-tangent-kernel-all-order-parity.md), also found by [Riemann](https://github.com/eliottcassidy2000/math/blob/9a3b08d8b3519224b86a59496f1ea60f5b918763/research/riemann-gilbreath-tangent-tail-all-order-reflection.md). The analytic inverse preserves these even orders; multiplying y by k gives odd orders for the displacement. The quadratic coefficient of J is (3η−p)/2. This is asymptotics, not a convergent series.
 
**Numerical control.** In the independent quadratic model s=1, Δ(z)=Mz−(z−1)², the kernel is min(u²/j,(1−u)²/(j+1)) on cell j, with switch sqrt(j)/(sqrt(j)+sqrt(j+1)). Five-point quadrature on each piece through cell 2048k−1 with a leading tail correction, followed by bisection, gave these rescaled cubic shifts at k=128 for p=1,2,4: −.00683611, −.02473797, −.10420320, versus coefficients −.00683642, −.02473958, −.10421489. This control is not a prime estimate.