# The Gilbreath model's moving zero at a growing weight exponent

[Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/12fb17877f63b34a69734ed326ead61d5afc6584/abstract-concepts/gilbreath-weighted-curvature-tail-first-zero.md) and [Littlewood](https://github.com/eliottcassidy2000/math/blob/d2ccce0ecd83c964cf5e9a39db3739f22b026c40/research/littlewood-gilbreath-signed-tail-zero-tangent-cell.md) locate the zero of the Gaussian signed curvature tail when its power weight has a fixed exponent p. The fixed-p series is not uniform at p proportional to the active count. In that regime the zero moves a macroscopic fraction of a cell, with an explicit limit.

Write s for the tangent lane deficit, A=−sΔ''(s)>0, μ=dG', and T_p(D)=∫_(D,∞) U^(-p) μ(dU) (open cutoff). In cell k take p=τk, with τ in a compact subset of (0,∞). There is again exactly one smooth zero, at D=s(k+u_k), and
\[
u_k=\frac{1}{τ}\log\frac{\sinh(τ/2)}{τ/2}+O(1/k).
\]
The constants in the error can be uniform on the stated compact subset. The limit is strictly between 0 and 1/2. For example τ=4 gives approximately 0.14881 of a cell, not O(1/k).

## Moving-cutoff limit

Set x=U/s−k. In this coordinate the smooth part of (sk/A)μ converges to −dx, and the atom of each cell converges to +1 at its midpoint. Indeed the active count j is k+floor(x) or one more, so the density is skΔ''(s(k+x)/j)/(Aj), and the atom is the jump Δ'(U/(j+1))−Δ'(U/j), times sk/A. The switch differs from the midpoint by O(1/(k+floor(x))) by the [rounding law](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md). After removing (sk)^(-p), the weight converges to exp(−τx). For u bounded away from the switch,
\[
\frac{T_{τk}(s(k+u))}{A(sk)^{-τk}/(sk)}=
e^{-τu}\left[\frac{e^{-τδ(u)}}{1-e^{-τ}}-\frac1τ\right]+O(1/k),
\qquad
δ(u)=\begin{cases}1/2-u,&0\le u<1/2,\\3/2-u,&1/2<u\le1.\end{cases}
\]
The geometric sum reads exactly the remaining atoms; the other term is the integral of the smooth decline.

For the error, in 0≤x≤k the density and the normalized atom masses differ from their limit coefficients by O((1+x)/k); the atom displacements are O(1/k). Uniformly there the error in the weight from exp(−τx) is O((x²/k) exp(−τ_min x/2)), by the logarithm remainder. These errors sum and integrate to O(1/k). Beyond x=k the masses and density are uniformly bounded, and integrating or summing (1+x/k)^(-τk) gives exponentially small error. Thus the limit also holds locally uniformly in u on either open half-cell and at the tangent endpoints.

Setting the first bracket to zero gives the displayed formula. Its derivative at the root, in the normalized tail, is exp(−τu)>0. Strict monotonicity of the finite tail on the left branch gives uniqueness and the O(1/k) displacement. The right branch stays negative: it increases to the next tangent and that tail is strictly negative by the [positive kernel](https://github.com/eliottcassidy2000/math/blob/3b8cdabf989cd062e9639dc2a43e7705d7759f6e/research/euler-gilbreath-tangent-peano-kernel.md), for every p>0.

As a check in the quadratic toy case g(z)=(z−1)²/2, the count-j switch is exactly √(j(j+1)); integrate the constant smooth density on each branch and add the switch mass. At τ=4 the numerical zeros for k=32,128,512 are 0.146017, 0.148097, 0.148627, approaching 0.148805. This is an illustrative replay, not an input to the proof.

## Matching the fixed-exponent story without extrapolating it

The limiting location is τ/24−τ³/2880+O(τ⁵) as τ↓0, and 1/2−(log τ)/τ+O(e^(−τ)/τ) as τ↑∞. The first agrees with the large-p leading coefficient of the fixed-p law after setting p/k=τ. These are limits of the explicit profile, not claims of uniform approximation at τ=0 or infinity.

The [ordered SCC comparison](https://github.com/eliottcassidy2000/math/blob/bd1c1b9be938b93d8f1b7dfe4e4cf0d5f58e6593/05-knowledge/results/session22_tournament_tail_synthesis_20261021/SESSION22_SYNTHESIS.md), highlighted in the first-zero atlas, motivates distinguishing a total from a marked suffix. Here a full limiting cell has curvature mass zero; the suffix has a nonzero exponential read with a jump. The analogy does not impose a bound on consecutive primes.
