# Fixed-curvature negative Vieta hits have an exact dyadic Mellin law
2026-12-22. This is an average over coefficients with one specified curvature I, counting actual dyadic states rather than all terminal pairs. It complements the [effective negative-height theorem](https://github.com/eliottcassidy2000/math/blob/707e4aa47bce0d40b24734d14da9b27232b85686/research/erdos-fermat-fixed-coefficient-eventual-coprimality-sunit-negative-height.md) and [all-b terminal sieve](https://github.com/eliottcassidy2000/math/blob/7fb36f861c6a1d926be17c9b69b8d7e38db81437/research/euclid-fermat-negative-vieta-divisor-monoid-sieve-density-and-davenport.md).

Fix I>=3 and write κ=sqrt(I²-4)/2. Let N_I(H) count marked pairs x=2^k,y>=1, k>=0 satisfying
  h=Ixy-x²-y²-x-y, 1<=h<=H, h=1-I mod3.
Then b=I+64h=1 mod3 and b>=7, and these are actual negative Vieta states. No primality of q=1+64xy or divisibility by F_(k+4) is assumed.

**Theorem.** As H tends to infinity,
 N_I(H)=sqrt(H) Ψ_I(τ)+O_I(H^(1/4)+log H),
 τ=log_2(sqrt(H)/κ),
 Ψ_I(τ)=2 sum_{j∈Z} ρ_(j mod2) F(2^(j-τ)),
 F(u)=u-sqrt(max(0,u²-1)),
 ρ_even=(1 if I=2 mod3 else 2)/3,
 ρ_odd=(1 if I=0 mod3 else 2)/3.
The error constant is ineffective if we use the sharper fixed-I Subspace theorem height below; using Erdős's effective height yields O_I(H^(1/4)+(log H)^2(1+log log H)) instead.

The profile is continuous, positive, nonconstant and has exact fundamental period1 for I=1 mod3 and period2 otherwise. Its Fourier coefficients on period2, with w_n=πn/log 2, are
  Ψ_hat(n)=[ρ_even+(-1)^n ρ_odd]/log 2 × sqrt(π) Γ((1-iw_n)/2)/(2(1+iw_n) Γ(1-iw_n/2)).
In particular the mean is 2π/(3 log2) if I=1 mod3 and π/(2 log2) otherwise. Prime-marked states, even before testing divisibility by a Fermat number, number only O_I(sqrt(H)/log H).

## Fixed-I height, ineffective but sharper
Write λ±=(I±sqrt(I²-4))/2, and γ±=−1/2 ∓(I+2)/(2sqrt(I²-4)). The quadratic formula for y gives, uniformly when x≫_I sqrt(H),
  y=λ± x+γ±+O_I((H+1)/x).
For fixed I and every ε>0, all dyadic x in the actual state satisfy x<=C_(I,ε)(H+1)^(1+ε). Indeed if x>(H+1)^(1+ε), the absolute product of the three independent real forms x,z,y-λ± x-γ± z on (x,y,z)=(2^k,y,1), multiplied by the three 2-adic coordinate absolute values, is O_I((H+1)/x). This is O(x^(-ε/(1+ε))) and the height of the vector is O_I(x). The [p-adic Subspace Theorem of Schlickewei](https://doi.org/10.1515/crll.1976.288.86) puts all sufficiently large solutions in finitely many fixed proper rational planes. On each plane either x is bounded or y is a rational affine function of x. The latter cannot approximate an irrational slope λ± with error tending to zero. Thus there are only finitely many violations and the constant is ineffective. This proves the sharper k<= (1+ε)log_2(H+1)+O_(I,ε)(1), valid for fixed I rather than uniformly over growing curvature. Taking ε=1 makes the number of possible k O_I(log H).

## Exact dyadic volume and Mellin coefficients
Complete the square:
  h=R(x)-(y-(Ix-1)/2)^2,
  R(x)=κ² x²-(I+2)x/2+1/4.
For h in [1,H], the two y intervals have combined length 2[sqrt(max(R,0))-sqrt(max(R-H,0))]+O(1) (unit boundaries affect the integer count by O(1)). Mod3, x=1 for even k and x=-1 otherwise. The congruence reduces respectively to (y+1)(y-I)=0 and (y-1)(y-(1-I))=0. Their number of distinct roots gives precisely ρ_k above. Therefore each interval count has this density times length plus O(1).
Replace R(x) by κ²x²: for x<=C_I sqrt(H) the square-root Hölder bound gives error O_I(sqrt x), summed over dyadic x to O_I(H^1/4). Above that threshold the derivative of the difference of square roots is O_I(H/x³); the error O_I(x) in R yields summable O_I(H/x²). Summing integer rounding over the O(log H) possible k gives the asserted error. Extend k to all integers: the negative tail contributes O_I(1), and the high tail after an upper cutoff k>=2 log2 H contributes O_I(1). This proves the main formula, with convergence of the profile uniform in τ because F(u)~u near zero and ~1/(2u) near infinity.

For -1<Re s<1,
  M_F(s)=integral_0^∞ F(u) u^(s-1) du
        = sqrt(π) Γ((1-s)/2)/(2(1+s) Γ(1-s/2)).
Proof: write F(u)=1/2 integral_0^min(1,u²) (u²-v)^(-1/2)dv; interchange integrals then substitute u=sqrt(v) t and t^-2=w. This gives 1/[2(s+1)] B((1-s)/2,1/2). Unfolding the j-sum over one period2 with exponential e^(-π i n τ) yields the displayed Fourier coefficient. Gamma has no zeros, so every even Fourier coefficient is nonzero, and odd coefficients vanish iff the two densities agree. Hence fundamental period exactly 1 or2 with nontrivial oscillation. At n=0, M_F(0)=π/2; this gives the two means. Stirling also gives harmonic decay O(|n|^-3/2); the root cusp at each integer τ fixes the non-smooth phase geometry.

## Prime-marked upper bound
For fixed I the y intervals have lengths O_I(min(x,H/x)), with comparable nonzero lengths away from fixed small x. Cut at x<H^1/4 and x>H^3/4. The total state count on these tails is O_I(H^1/4+log H) by geometric sums and height. In the middle each wing has length of order at least H^1/4 with constants I. The prime q=1+64xy lies in an interval of length 64x times the y length, in the single progression 1 mod64x. The [Montgomery–Vaughan Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708) applies with modulus64x, whose totient is32x. Ignoring the mod3 condition is an upper bound. It gives O_I(min(x,H/x)/log H) primes per marked wing; summing over k produces O_I(sqrt H/log H). Genuine Fermat factors form a subset; no lower bound is claimed.

Exact *prefix* arithmetic audit through k=50, H=100,000,000: for I=3,4,5,7,13 counts are 22674,29184,22909,29018,28852; predictions respectively 22691.62,29202.65,22920.55,29025.60,28863.34. The prefix audit uses the exact integer squared inequalities 4<=Δ-v²<=4H, v=2y-(Ix-1), Δ=(Ix-1)²-4(x²+x), counting the two parity-compatible intervals mod3. It does NOT certify that no larger k exists at those H; the asymptotic proof handles the whole count.

Three older archive lenses: [Gaussian eighth harmonic and E8 dyadic trace clock](https://github.com/eliottcassidy2000/math/commit/5acd728016781a6507370967d147b36278989e81) suggests a genuinely discrete harmonic register; [Pollock cusp field law](https://github.com/eliottcassidy2000/math/commit/5d728a5f03347e7aea7bdedbc45f254e9c48c81b) motivates separating an actual square-root cusp from a scalar error; [stable bridge-range Mellin transform](https://github.com/eliottcassidy2000/math/commit/333e24f2fc779259ab48a05deca9593e9d7c7c8c) supplies another exact Mellin projection of a geometric observable. Here the two-adic parity of the actual exponent selects the period, and the cubic shift cannot be dropped when invoking the Subspace Theorem. None of this proves no additional Fermat primes.