# Small critical windows: rare switching gains come from one endpoint

The [Brownian critical-window law](https://github.com/eliottcassidy2000/math/blob/ca732bc4ea620fc68a43de80100ea24ac91fcee2/research/ramanujan-gilbreath-fair-matcher-brownian-critical-window.md) yields a nonnegative gain Y_α after subtracting the **best take-all phase on that same strip**. Here α=lim λ√N, with the critical-window limit taken first. As α→0,

    P(Y_α>0) ~ (2α/√(2π)) exp(−2/α²),
    (Y_α/α² | Y_α>0) → Exponential(rate 4),
    E Y_α ~ [α³/(2√(2π))] exp(−2/α²).

Thus the order-one critical law mostly equals the best unswitched answer when α is small. When switching really helps, the conditional mean gain is asymptotically α²/4. The similar-looking α/√(2π) term in the deterministic-baseline mean is the benefit of picking the unswitched starting phase, not of deleting sites.

## A positive gain is a single endpoint excursion to first exponential order

Let W=αB, W(0)=0. By sign symmetry restrict to W(1)≥0, so the reference phase is plus. Any other phase choice reverses a union of disjoint intervals. The gain of an interior reversed interval [s,t] is W(s)−W(t)−2, because it pays two switches; a reversed prefix or suffix pays one. The entire strip flipped gives nonpositive gain under this reference choice.

For any y≥0, the probabilities of a prefix gain >y and of a suffix gain >y, each intersected with W(1)≥0, are exactly the normal upper tail at 2(1+y)/α. This is the reflection principle for hitting −(1+y) and ending nonnegative; for a suffix apply it to the reversed increments W(1)−W(1−t), which have the same Brownian law and the same terminal value.

The only way the optimal gain differs from the best of these two one-endpoint gains and zero is if an interior interval gives positive gain or both endpoint gains are positive. Each is exponentially rarer. On the first event, a path ending nonnegative has a drawdown of at least two, hence at least two upward variation and total variation at least four. On the second event the path visits below −1 and above W(1)+1. In either temporal order its total variation is at least four. These are contained in the respective closed drawdown and endpoint-extrema sets with the same variation bound. The rate in [Schilder’s Wiener-space large-deviation theorem](https://research.ibm.com/publications/some-asymptotic-formulas-for-wiener-integrals) is (1/2)∫|ẇ|², which is at least 8 on either closed set by Cauchy–Schwarz. Therefore for every fixed η>0 and sufficiently small α,

    P(Y_α>y) = 4 Φ̄(2(1+y)/α) + O_η(exp(−(8−η)/α²)),    y≥0.

The error bound is uniform in y because it uses the zero-threshold exceptional event. The factor four counts two ends and two signs; the probability of terminal zero is zero. Applying Gaussian tail asymptotics with y=0 gives the first claim. With y=zα², the ratio of tails tends to exp(−4z), giving the conditional law.

## Mean without integrating a uniform tail error across the whole half-line

Differentiate the [explicit Brownian mean series](https://github.com/eliottcassidy2000/math/blob/ca732bc4ea620fc68a43de80100ea24ac91fcee2/research/ramanujan-gilbreath-fair-matcher-brownian-critical-window.md). Poisson summation of the Gaussian gives

    d/dα E Y_α = (2/√(2π)) Σ_(j≥1) exp(−2j²/α²).

The zero initial mean and a one-sided Laplace estimate ∫₀^α exp(−2/t²)dt ~ (α³/4)exp(−2/α²) give the stated mean. As a check, [α, exact mean by quadrature, leading-tail probability, mean/(α² times leading-tail probability)]:
`[[0.8,0.0032066194866051155,0.024838661303116565,0.20171549853984413],[0.6,0.0001344934627619783,0.0017162413327900107,0.2176808966075152],[0.5,0.000007145258432406,0.00012668496733282306,0.2256071444888701],[0.4,4.27693242706777e-8,0.0000011466062875220645,0.23312995890631],[0.3,1.129702379905605e-12,5.2335698744563094e-11,0.23984104476911805]]`.
The last column should tend to 1/4. The leading-tail probability in this check excludes the exponentially smaller overlap and interior terms; it is not a simulated estimate.

The support mechanism differs from the [rare reset cycles near defect price two](https://github.com/eliottcassidy2000/abstract-structures/blob/eb4509d04a7cfc90553ed7ea91db74eeb5ca586c/research/gilbreath-growing-wheel-first-facet-endpoint-regeneration.md): here rare events occur **after** a finite-strip critical scaling, and their exponential scale is α⁻² rather than an inverse price decrement. An actual-prime transfer would first need the functional CLT for agreement signs from the critical-window note. These rare-event asymptotics then concern the limit law, not simultaneous prime-window moderate deviations or a proof of the leading wall.
