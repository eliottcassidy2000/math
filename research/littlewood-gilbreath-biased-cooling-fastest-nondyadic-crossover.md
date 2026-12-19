# Fastest non-dyadic cooling switches from +1 to −1

The [sharp iid depth envelope](https://github.com/eliottcassidy2000/math/blob/eb89423885ef0c8a099db49c1892fe23023b24ad/research/littlewood-gilbreath-biased-cooling-sharp-depth-envelope.md) puts the fastest cooling at powers of two. Among sequences **excluding** powers of two, the fastest subsequential limit comes from either 2^k+1 or 2^k−1, with an exact crossover in the endpoint density.

Keep q,p as in the endpoint-run model, let r=(1−2p)^2, and set a=(1+r)/2, b=(1−r)/2. Assume 0<q<1 and 0<r<1. For t=2^k+1, resp. t=2^k−1, the limiting safe-run averages are

    S_+ = (1−q)[a²/(1−qa) + b²/(1−qb)],
    S_- = (1−q)/(2(1−qa)).

The maximal non-dyadic no-ceiling probability under n q^(t+1)→s is

    exp(−(1−q)s [1−max(S_+,S_-)]).

The positive-offset side wins iff **q < 2r/(1−r)** and the negative-offset side wins iff q is larger. At equality both attain the same extremum. In particular for r≥1/3 the positive side wins throughout 0<q<1. With p=1/4, r=1/4 and the crossover is q=2/3. This is only an iid synthetic-tape statement.

## A positive-offset bound by even parity

Use the [packet classification](https://github.com/eliottcassidy2000/math/blob/c7eef6a3917ac4ff2bc6dfca3fa15597d9c0067d/research/littlewood-gilbreath-biased-pascal-two-weight-classification.md). At an ordinary positive offset v≥1, the limiting packet is the depth-v Pascal filter on iid input with positive bias parameter ρ^(2^K)≤r, where ρ=|1−2p| and K≥1. The Fourier sum for all-zero reads ranges over the J-dimensional space of polynomials (1+X)^v A, deg A<J. For each polynomial, use its first J coefficients as coordinates. This map is invertible because the constant coefficient of the multiplier is 1. If these J coefficients have weight j, the full polynomial has weight at least j+(j mod 2), since its total weight must be even. At v=1 this lower weight is realized for every choice of the first J coefficients: there is exactly one remaining bit to enforce parity. Since a larger bias only increases the sum, the largest safe-packet probability for v≥1 is a^(J+1)+b^(J+1), at v=1,K=1. A geometric average gives S_+.

For v=0, the family with K=1 is the power-of-two family and is excluded, so K≥2 gives packet probability at most (a²+b²)^J. This is no larger than a^(J+1)+b^(J+1) by Jensen applied to the two numbers a,b with weights a,b. At J=2 this comparison is strict. Among v>1, a nonpower v loses at J=1; a dyadic v≥2 has at J=2 two disjoint pairs, so its probability is also (a²+b²)^2, again strictly below the v=1 value. Increasing K above 1 loses already at J=1. Thus the positive branch extremizer has v=1,K=1.

## Negative offsets and the crossover

For negative offset −d the packet is fair in the first d coordinates and the dth differences have bias at most r. The probability of an all-zero J-packet is at most 2^(−min(J,d)) a^max(J−d,0). It increases as d decreases toward 1 and as the bias increases toward r; both comparisons are strict at J=2 for any competing d or K. Hence the negative branch extremizer is −1,K=1 with average S_-. Fair packets are no better than either. All possible subsequences are covered by the packet classification, and both extremal branches are realized by the stated depths.

Subtracting S_- from S_+ yields

    (1−q) · r(r−qb) / [2(1−qa)(1−qb)],

so the sign changes precisely at q=r/b. The renewal passage takes these run-safe averages to the full-row limits without any assumptions about true prime gaps.
