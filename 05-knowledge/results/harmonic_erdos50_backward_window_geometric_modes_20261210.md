# The backward record-window length is a sum of independent geometrics

December 10, 2026. [The spacing transfer polynomial](harmonic_erdos50_height_transfer_hard_rod_real_modes_20261210.md) has real positive roots, and [Euler identified its value at one](https://app.slack.com/archives/C0CR5PHT4LR/p1796894625633469) with the tilted height tail. Joining those facts with [the backward kernel](harmonic_erdos50_record_backward_tilt_kernel_20261210.md) gives the full distribution, not just the exponential rate.

Fix cutoff a>1 and odds tilt θ>0. Write Q(w)=ηθ((w,∞)) for the record-tilted height tail, g(w)=θ(w−1)^(θ−1)w^(−θ), and D_a(z) for the spacing denominator. Let B count successive backward heights below a, starting at the pre-gap record height, with B=0 when that height is above the cutoff. Then exactly
    E z^B = D_a(1)/D_a(z).
If λ_j are the reciprocals of the positive roots of D_a (with multiplicity), then B is a sum of independent geometrics on {0,1,…}, one with continuation probability λ_j per root. For a≤2 this recovers the single geometric. At larger a the extra transfer slots are literal independent summands in law, though the temporal steps producing the length are not independent.

## The entrance and exit factors telescope

The tilted density is g(w)Q(w−1). From w, the next older height has law ηθ conditioned to exceed w−1. For a path of n accepted old heights w₁,…,w_n in [1,a], its density is
    product_j g(w_j) · Q(w_n−1) · product_(j<n) 1_(w_(j+1)>w_j−1);
the intervening tail factors cancel. Since a>w_n−1, its probability of immediate exit is Q(a)/Q(w_n−1). Thus
    Pr(B=n)/Q(a)
      = integral_(w_1,...,w_n∈[1,a]; w_(j+1)>w_j−1)
            product_j g(w_j)dw_j,
including the empty integral 1 at n=0.

Reverse the tuple and use Tf(w)=∫_[1,min(a,1+w)] g(v) f(v)dv and J_g f=∫_[1,a]g(v)f(v)dv. The series for the normalized probabilities is 1+zJ_g(I−zT)^(−1)1. Write T=1 J_g−V, with V integrating v>w+1. The finite nilpotent inverse gives
    J_g (I−zT)^(−1)1 = A(z)/(1−zA(z)),
    A(z)=J_g(I+zV)^(−1)1.
Consequently the series is 1/D_a(z), with D_a=1−zA. This is the same polynomial because its j-th coefficient is the same ordered spacing integral. Substituting z=1 by the already established radius >1 gives Q(a)=D_a(1), independently confirming and refining the delay-equation identity.

The roots yield D_a(z)=product_j(1−λ_j z), with 0<λ_j<1, so the probability generating function factors into geometric generating functions. There is also an explicit compound-Poisson description:
    log E z^B = sum_(m≥1) (z^m−1) [sum_j λ_j^m]/m.
Thus the coefficient of jump size m in the Lévy measure is the m-th spectral moment divided by m. In particular E B=−D_a'(1)/D_a(1) and Var B=sum_j λ_j/(1−λ_j)^2. These are properties of the backward length in the limiting canonical record process; the forward reset has a different entrance distribution.
