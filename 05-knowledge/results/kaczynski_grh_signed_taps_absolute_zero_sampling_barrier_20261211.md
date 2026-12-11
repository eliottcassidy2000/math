# Signed dilation taps cannot beat the absolute-zero conductor cost

The [four-tap split-prime criterion](kaczynski_grh_four_tap_polylog_split_prime_cutoff_20261211.md) reduces its forward residue sum by moving support out by a power of log(q). The previous sharpness observation treated nonnegative dilation gates and the supremum on the critical line. In fact the same power is unavoidable even for **arbitrarily signed or complex taps** and for the **actual averaged zero measure**, not just its supremum. This is a barrier to arguments that bound every residue in absolute value, not to signed arithmetic cancellation.

## Theorem

Let m be a sufficiently large odd prime, let r≥1 with (m,r)=1, and pin an arbitrary primitive character ψ modulo r (the trivial character if r=1). Average χ=ψη over all odd characters η modulo m. They are primitive of conductor q=rm and have the same parity. Assume GRH for these characters. For any finite exponential polynomial

    B(s)=sum_j c_j a_j^(s−1/2),       c_j∈C,       1≤a_j≤A,

put L=log A. There is an absolute ε>0 such that if 1+L≤ε log m, then, for every fixed δ>0,

    E_η sum_(ρ_χ) |B(ρ_χ)|/(1+|Im ρ_χ|²)
       ≫_δ log(q+3) · A^(−δ) · |B(1/2+δ)|.                    (1)

Zeros are counted with multiplicity. There is no bound on the number of taps or the sum of the absolute coefficients. The endpoint tap B(s)=A^(s−1/2−δ) attains this order, by the usual weighted zero-count upper bound. The average over all Dirichlet characters modulo a prime m is at least half the displayed odd average when r=1.

In particular, at fixed real sensitivity δ=1/4, any bounded total absolute-residue budget requires A≫(log q)^4 in this range. General sensitivity δ costs (log q)^(1/δ). Replacing 1/(1+γ²) by the absolute first Riesz denominator |(1/2+iγ)(3/2+iγ)|^(−1) only changes absolute constants. Adding zeros to the multiplier at the principal or central exponent does not evade (1): apply it to the whole multiplier after its real-value normalization. The result leaves open cancellations between residues, prime-power corrections, a different sensitivity normalization, and an independent GRH proof.

## Free character trace gives actual zero samples in every short interval

Use Fourier convention hat h(u)=integral h(t)e^(−iut)dt. Choose a test for center y and halfwidth 0<b≤1,

    h_y(t) = (1−z²) [sin(2z)/(2z)]^4,      z=(t−y)/b.

It is at most the indicator of the open interval (y−b,y+b): outside it is nonpositive and inside at most one. Its Fourier support is at most 8/b (multiplication by 1−z² differentiates the compactly supported Fourier transform). It is an admissible entire test for the [Guinand–Weil explicit formula](https://academic.oup.com/qjmath/article/73/2/539/6378791), with decay O_y,b((1+|t|)^−2) on fixed horizontal strips. Also

    integral h_y(t)dt = (13π/48)b,
    integral |h_y(t)| [1+log(1+|t−y|)]dt ≪ b.

For the first identity use integral sinc(z)^4 dz=2π/3 and integral z² sinc(z)^4 dz=π/2, with sinc(z)=sin(z)/z; the second integral follows by expanding sin^4 z into cosines. The second bound is immediate from the quadratic tail.

Take 8/b<log(m−1). In the averaged explicit formula every prime-power term vanishes **exactly**: its integer n is below m−1, and the odd character trace is zero unless n≡±1 modulo m. The pin ψ has no effect on this vanishing. Thus the averaged sum of h_y at the ordinate zeros equals

    (1/(2π)) integral h_y(t)
       [log(q/π) + Re Γ'/Γ((1/2+κ+it)/2)] dt,

where κ is the common parity (0 or 1). This uses the standard normalization of the completed Dirichlet function. The gamma term is log(2+|y|)+O(1+log(1+|t−y|)) uniformly in y,t, by the digamma asymptotic on the two fixed vertical lines and comparison of log(2+|t|) with log(2+|y|). GRH makes the arguments of h_y real, so the minorant inequality gives, uniformly in y,

    E_η #{γ_χ∈(y−b,y+b)} ≫ b log(q+3).                         (2)

The short-window scale is supplied by the free factor m, but the mass in that window reads the full conductor q. This is a lower-bound counterpart of the [prime-channel/full-zero-conductor separation](grh_dirichlet_channel_entropy_singular_height_windows_20261211.md).

## A weighted L1 comparison, without a total-variation hypothesis

Set f(t)=B(1/2+it) and w(t)=1/(1+t²). Its Fourier frequencies lie in [0,L]. With a smooth cutoff equal to one on [−1,1], apply the convolution multiplier iξ times that cutoff at scale 1+L. Its kernel has weighted L1 norm O(1+L) for weight 1+u². Using w(t+u)≤2(1+u²)w(t) under the integral gives the weighted Bernstein bound

    integral |f'| w ≪ (1+L) integral |f| w.

Partition the real line into intervals I of length 2b; endpoints may be omitted in zero counts. Let w_I=inf_I w and f_I=inf_I |f|. The ratios of w across each interval are at most exp(2b), and

    integral |f| w ≤ exp(2b) sum_I 2b w_I f_I
                     + 2b exp(2b) integral |f'| w.

Choose b=c/(1+L) for a sufficiently small fixed c. The second term is at most half the left side by Bernstein. The hypothesis ε small ensures 8/b<log(m−1). Apply (2) to the disjoint intervals. This proves the weighted sampling inequality

    E_η sum_γ |f(γ)|w(γ) ≫ log(q+3) integral |f|w.

This supplies the needed L1 inequality directly; an L2 estimate divided by the filter supremum would not be uniform over highly signed taps.

Finally F(z)=A^(−z) B(1/2+z) is analytic and bounded on Re z≥0, with boundary modulus |f(t)|. The half-plane Poisson kernel at δ gives

    A^(−δ)|B(1/2+δ)|
      ≤ (1/π) integral δ/(δ²+t²) · |f(t)| dt
      ≪_δ integral |f(t)|w(t)dt.

This proves (1). The full right-hand analyticity, not coefficient positivity, is the controlling constraint. The next independent direction is to estimate a *signed* functional of the prime or zero sample rather than seeking smaller absolute samples from the same finite-range dilation model.

## Composite free factors and an individual-character range

The same conclusion (1), with the same absolute bandwidth allowance up to a change in ε, holds for **every sufficiently large free factor m admitting primitive characters** (m not congruent to 2 modulo 4), provided (m,r)=1. Average over its primitive odd characters. In particular free factors 3^k or 2^k are allowed. The prime sum need no longer vanish exactly, but has a uniformly negligible bound.

Indeed the primitive trace S_m(n)=sum_(η primitive mod m) η(n), for (n,m)=1, is

    S_m(n)=sum_(d|m, d|n−1) μ(m/d) φ(d).

It follows that |S_m(n)|≤gcd(m,n−1) by sum_(d|N)φ(d)=N. At nonunits the trace is zero. The odd trace is (S_m(n)−S_m(−n))/2 and its count is (φ*(m)−S_m(−1))/2. Here |S_m(−1)|≤2, and φ*(m)≫_ε m^(1−ε) for each fixed ε>0: this follows from the local factors p−2 at exponent one and p^(k−2)(p−1)² at exponent k≥2, including the allowed powers of 2. Hence the absolute average odd trace is O(m^(−7/8)(n+1)), using ε=1/8. Choose the minorant bandwidth to have exp(8/b)≤m^(1/2). The prime contribution is then bounded uniformly in y by

    O(b m^(−7/8) sum_(n≤m^(1/2)) Λ(n)(n+1)n^(−1/2))
      = O(b m^(−1/8)),

by the elementary Chebyshev bound and partial summation, since the Fourier transform of the minorant has supremum O(b). This proves (2) as before. For a single prime power m=p^k, k≥2, the prime terms even vanish exactly as long as exp(8/b)<p^(k−1)−1 by the same primitive trace formula.

For **one primitive character of conductor q**, with no free averaging, (1) still holds without E_η in the smaller range 1+L≤ε log log(q+3). In this case use the absolute prime sum bound O(b exp(4/b)); choose bandwidth so exp(4/b)≤(log(q+3))^(1/2). The conductor main term still gives (2). The same L1 and half-plane arguments then apply. Thus tiny physical tap spans cannot beat the absolute-mass cost even for a specified primitive character; the free trace is what pushes the range to polynomial-scale A.
