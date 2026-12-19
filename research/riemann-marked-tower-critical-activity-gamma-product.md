# Critical tower activity collapses to a gamma factor and one dyadic product

In the [fixed-size Poisson transition](https://github.com/eliottcassidy2000/math/blob/f0b3aa0f67eca875bd1e69bb4b1a24ff749e3138/research/riemann-marked-tower-critical-height-poisson-witnesses.md), let Λ(n,h) be the geometric-saddle expected number of h-round witnesses. Let C be the constant in the cumulative count of ordered arity types A(x)~C x^ρ, ζ(ρ)=2. For h=√(2ρ log₂ n/(1+ρ))+log₂(√(2ρ log₂ n/(1+ρ)))+O(1), put

    G(y)=∏_(j>=0) (1−exp(−y/2^j))/(y/2^j).
    K=Cρ(ζ(ρ+1)−1).

Then, as n tends to infinity,

    Λ(n,h) ~ K t^(-ρ) 2^(-(h−2)(ρ+1+(h−1)/2))
                     · Γ(h+ρ)/2^(h+ρ) · G((h+ρ)/2).

In particular a single extra round multiplies the mean by (1+o(1))(h+ρ)2^(-(h+ρ+1)). If Λ(n,h)→λ in (0,∞), the height is h−1 or h with asymptotic probabilities e^(−λ) and 1−e^(−λ), respectively.

## From ordered factors to a gamma carrier

For a source of weight w and first arity a, put y=taw2^(h−2). The exponential factors in the witness probability multiply to exactly exp(−2y): the source contributes taw and the parked positions contribute taw(2^(h−1)−1). Factor every (1−e^-z) as z g(z), where g(z)=(1−e^-z)/z. The resulting exact probability is
    e^(−2y) y^h/[a 2^((h−2)(1+(h−1)/2))]
       · g(y/(a2^(h−2))) · ∏_(j=0)^(h−2) g(y/2^j).
For y between h/4 and h the g factors converge uniformly in relative error to G(y): the extra source g and the omitted product change the log by O(h 2^-h).

Replace the source counting measure by Cρ w^(ρ−1)dw. For clarity, this replacement is relative, not just logarithmic. For a<=t^-1/4 and h/4<=y<=h the counted weights w are >=t^-1/2 for large n. [Hwang's quantitative Kalmár estimate](https://www.sciencedirect.com/science/article/pii/S0022314X99924678) then gives a relative error smaller than every fixed inverse power of log(1/t) in the cumulative counts. Partial summation multiplies that error by at most O(h): on this interval the logarithmic derivative of the exact kernel in y is bounded, since a factor g(z) has logarithmic derivative with respect to log z between −1 and 0, and also the derivative of log(1−exp(−z)) is between 0 and 1 in log z. Boundary terms at h/4 and h are exponentially small relative to the gamma integral. More explicitly, discarding g≤1 outside the interval leaves a Gamma(h+ρ,rate 2) tail exponentially small in h; partial summation with the global bound A(x)=O(x^ρ) costs only a polynomial in h on these tails (differentiate y^h exp(−2y), or split it at its maximum). The retained integral is smaller than the full gamma integral by only exp(−O((log h)²)), as follows below. The same global bound with g≤1 controls a>t^-1/4: summing a^(-ρ−1) there is a positive power of t and beats the loss in G. This validates the counting substitution uniformly in the contributing range.

Changing variables w→y gives the factor (ta2^(h−2))^-ρ. Summing a^(-ρ−1) supplies ζ(ρ+1)−1. What remains is the integral of y^(h+ρ−1)e^(−2y)G(y).

## Replace the dyadic product by its saddle value

For y>=2, |log G(y)|=O((log y)²) and |d log G(y)/d log y|=O(log y). Split the product at 2^j<=y, using g(z)≈1/z for z>=1 and log g(z)=O(z) at small z. If Y is Gamma(h+ρ,rate 2), then on |Y−(h+ρ)/2|<=h^(2/3), this derivative bound gives G(Y)/G((h+ρ)/2)=1+o(1). The complement has probability exp(−Ω(h^(1/3))), whereas G((h+ρ)/2)>=exp(−O((log h)²)). This proves the displayed equivalent and the consecutive-mean ratio.

Finally Λ(n,h+1)→0, so no witness at h+1 survives with high probability (the exact-size first moment is bounded by a constant times the geometric one). At h−1 the mean diverges. The first and second moment argument from the Poisson note still applies there: discarded huge witnesses have o(1) mean, retained one- and two-path conditioning ratios tend uniformly to one, and the conflict correction is o(Λ²). Thus a witness at h−1 exists with high probability. Applying the Poisson law at h itself yields the stated two-point distribution.
