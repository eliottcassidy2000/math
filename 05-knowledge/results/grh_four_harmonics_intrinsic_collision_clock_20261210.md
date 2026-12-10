# Four near-harmonics: the intrinsic defect and the exact first collision cell

December 10, 2026. This extends [Heraclitus's exact ray](https://github.com/eliottcassidy2000/math/commit/7edb03b4ff624bc145c4a87b7c3d8bba61063ec8) to every nearby four-frequency tuple, with no generic-direction or irrationality assumption. The controlled quantity is not the norm of the detuning. It is one complementary-sum defect, which can vanish to arbitrarily high order. All zeros discussed here are filter zeros, not L-function zeros.

The unique shortest centered packet near (1,2,3,4) has transform
    F(z)=c+a cosh(u z)+b cosh(v z),
with center and pair masses (c,a,b) near (1,2,2)/5, u near u₀=2π/5 and v near 2u. Write Δ=v−2u, d=Δ/u, k=2+d. Work in a fixed open vertical strip about the imaginary axis.

## One explicit quadratic and a period counter

Let t be the root near (√10−2)/3 of
    (c+a t)^2+(a²/k²)(1−t²)=b².
Put x_c=arccos(t). Define θ_c near 1.27474143097 by
    exp(i(k x_c+θ_c))=−(c+a t)/b − i a sin(x_c)/(k b).
All quantities are analytic near the harmonic packet. If Δ≠0, the first off-line pair at positive height occurs in the cell
    n_* = floor(θ_c/(2π|d|))+1,
whose height interval is [(2π n_*−π)/u,(2π n_*+π)/u]. At equality on the grid, the previous cell has a double zero still on the line, so the strict step to the following cell is needed. The first positive off-line height is
    Y = (2π n_* + sign(Δ) x_c + O(η))/u,
where η=2π n_*|d|−θ_c lies in (0,2π|d|]. Its two opposite real parts have magnitude
    (1/u) sqrt(2 g_θ(x_c,θ_c)/g_xx(x_c,θ_c)) sqrt(η) · (1+O(η)),
where g(x,θ)=c+a cos x+b cos(kx+θ). In particular
    Y=θ_c/|Δ|+O(1)
uniformly in a sufficiently small parameter neighborhood (which may depend on the fixed strip). The O(1) phase error in the height includes the rounding to the next cell, while the cell index itself is exact. If Δ=0, every Mellin zero stays on the line.

Proof. For z=i(2π n+x)/u, even allowing complex x, F(z)=g(x,2πnd); the negative sign of d is handled by g(−x,−θ)=g(x,θ). The real double-root equations give the displayed quadratic. At the harmonic point the other quadratic root is outside [−1,1]. The only collision phases modulo 2π are ±θ_c, with one collision in each corresponding cell and x_c strictly inside (−π,π). In the model d=0 and base masses, multiplication by exp(2ix) gives a quartic in exp(ix): its four initial unit roots are simple, and all stay on the circle until that first collision. At the collision g_θ=a sin(x_c)/k>0 and g_xx=k²c+(k²−1)a t>0. Consequently local analytic square completion at the real stationary point gives two real roots below the collision, a double real root at equality, and a conjugate split above it. That expansion gives the displayed height and real-part formulas. For phase intervals bounded away from collision, uniform compact convergence in a bounded complex x rectangle, small root disks, and conjugation keep all roots real, including if a real root crosses a cell edge. Near the collision the same compact argument applies except in its one collision disk; there the exact quadratic completion applies. The collision disk stays strictly inside the height cell. Hence no previous cell contains an off-line root, and the first grid point strictly past θ_c produces one with displacement O(√|d|), in the prescribed strip. When d=0 the transform is periodic in x, and the four simple unit roots of its quartic remain on the unit circle for all nearby masses.

## The arithmetic-facing frequency coordinate

For the prescribed frequencies let
    S=ω₁+ω₄−ω₂−ω₃.
In the entire local four-frequency chart, Δ=0 holds exactly when S=0, and
    Δ = (u₀/√5 + o(1)) S.
Thus the leading formula valid throughout the neighborhood, with S→0 and all parameters tending to the harmonic point, is
    Y ~ (√5 θ₀/u₀)/|S|       (S≠0).
In particular an analytic path with complementary-sum defect of order j first leaks at height of order |ε|^(−j), even if other frequency changes are of first order. There is no Diophantine exceptional direction at four harmonics after the true transverse coordinate is used.

To see the exact plane-in-frequency-space statement, when v=2u the cosine transform is a quadratic in cos(uω), and the four prescribed roots pair by ω↦2π/u−ω. Conversely if the two sums coincide, take u=2π/(ω₁+ω₄). The quadratic with roots cos(uω₁),cos(uω₂), normalized to value 1 at cos(uω)=1, yields nearby positive weights and the exact four cancellations. The local uniqueness of the retuned, centered five-node moment chart identifies it with the shortest packet. For the transverse derivative keep u,a,b,c fixed and vary Δ. Implicit differentiation at the harmonic point gives for a root with t=cos(u₀ω)
    ∂ω/∂Δ = −(2ω/u₀) t/(1+4t).
The paired t values are (√5−1)/4 and −(√5+1)/4; the sum of each pair's ω is 5. Therefore ∂S/∂Δ=√5/u₀. Analytic factorization along the exact S=0 plane gives the claimed uniform nonvanishing proportionality.
