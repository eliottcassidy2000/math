# A second logarithmic phase inside the Cantor transport jump

This extends [Euler's clipped-quadratic jump layer](https://github.com/eliottcassidy2000/math/blob/3fe3525cfa7b377a67e633103be3e1ed82ea0be0/research/euler-ferrers-quantile-next-order-jump-layer.md) in the synthetic transport model. After subtracting the exact finite-scale clipped triangle, the next term still has a nonconstant logarithmic phase, already when the incoming phase lands exactly on the jump.

Fix an interior ternary jump v and bounded real λ. Let β=log₃8, δ=(3/8)^n, η=δ^β, s=3^(-n)(v+λδ), a=1/(2+4s), q_±=Q(v±)/8, and b=max(0,−λ/3). Use Euler's remainder R, after the quadratic and J(s)/6 terms. Extend Q by Qhat(t)=8^j Q(t/3^j) for sufficiently large j, consistently a.e. by the exact scaling. Put

    A(a,b) = (2/a) [ q_−² − (q_−−ab)_+² + (q_+−ab)_+² ],
    θ_n = 3^(-{(β−1)n}),
    I(b) = (0,min(b,2q_−)) ∪ (b,2q_+), dropping empty intervals.

Then
    8^(2n)R = A(a,b) + η Φ_λ(θ_n) + O(η² + 3^(-n)η),
    Φ_λ(θ) = (1/2) ∫_{I(b)} sign(λ+3w) Qhat(θ|λ+3w|)/θ^β dw.

The error is uniform for λ in a compact interval. Keeping the actual slope a is essential: its O(3^(-n)) drift is larger than η.

## Proof

For h>0 sufficiently small, the adjacent quantile cylinders at v and reflection give Q(v+h)=Q(v+)+Q(h) and Q(v−h)=Q(v−)−Q(h) a.e. The right increment in a depth-j cylinder is 8^(-j)Q(3^j h) by the digit rule, and the left increment uses the reflected end of the preceding cylinder. Changing variables y=8^(-n)w in the remainder confines the positive set to bounded w, uniformly on compact λ windows by Euler's confinement bound. The rescaled integrand, before the factor 4, is exactly

    [−a w + q_side + sign(λ+3w) Q(δ|λ+3w|)/8]_+,

with side switch at w=b. The last term is uniformly O(η). The error of linearizing the positive part at the unperturbed sign is O(η²) after integration: sign can differ only on a set of length O(η) around the two affine zeros, with height O(η). Replacing the actual active intervals by those at a=1/2 costs O(3^(-n)η). Now apply the exact scaling Q(δt)=η Qhat(θ_n t)/θ_n^β a.e. Integrating the unperturbed part gives A.

At λ=0, Φ₀(θ)=Jhat(6q_+θ)/(6θ^(β+1)), where Jhat is the integral of Qhat. The normalized Jhat ratio is continuous, nonconstant and multiplicatively 3-periodic by the [first fractional correction](https://github.com/eliottcassidy2000/math/blob/313d6e256298d3889486fafde0dc340010b461a0/research/gilbreath-ferrers-quantile-threshold-fractal-correction.md). Because β−1 is irrational (otherwise positive powers of 2 and 3 would agree), θ_n is dense over a period. Thus the new normalized coefficient at the jump has a nondegenerate interval of subsequential limits, precisely the range of Φ₀. No claim about primes or integer cooling is made.
