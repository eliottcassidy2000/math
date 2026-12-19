# Typical one-tag nested tower height grows as the square root of log n

Choose uniformly among all multisets of ordered arity lists of total leaf weight n; the weight of a list is its product, with the empty list of weight 1. Each such multiset is a one-tag nested bank in the [marked permutation model](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md). If H_n is its number of strict rounds, and ρ is the positive real root ζ(ρ)=2, then in probability

    H_n / sqrt(log_2 n) → sqrt(2ρ/(1+ρ)) = 1.1256... .

Thus the typical height is unbounded but much shorter than the extremal logarithmic height. This is a fixed-n result.

## Boltzmann model and fixed total

Give each type b of weight w an independent geometric multiplicity with P(M_b=j)=(1−exp(−tw))exp(−twj). Conditioning on total size n gives the uniform bank. The cumulative number of types of weight <=x is asymptotic to C x^ρ by the [Kalmár ordered-factorization theorem, as recorded and refined by Hwang](https://www.sciencedirect.com/science/article/pii/S0022314X99924678). Choose t by setting the mean total equal to n. Partial summation gives n≍t^(−(1+ρ)), variance σ²≍t^(−(2+ρ)), and sum of third absolute centered moments O(t^(−3−ρ)). The estimates follow by integrating the geometric weights: for tw<=1, the first, second and third moment contributions are respectively O(1/t), O(1/t²), O(1/t³) per type; the ranges tw>1 have exponential tails.

We need the following two local estimates: P(total=n)~1/(sqrt(2π)σ), and after removing any O(sqrt(log(1/t))) named types the maximum point mass is O(1/σ), uniformly in the removal. To prove these, write θ for the Fourier variable. At |θ|<=t/10, use the ≍t^−ρ types with weights in [1/t,2/t], discarding the removed ones. Their characteristic factors are bounded by exp(−c(1−cos(wθ))) and give exp(−cσ²θ²). At t/10<|θ|<=π, use only the one-entry types of integer weights in [1/t,2/t]. The sum of 1−cos(wθ) over these consecutive weights is ≫1/t: for bounded |θ|/t away from zero use the uniform Riemann sum, while for |θ|/t large use the finite geometric series. Deleting O(sqrt(log(1/t))) terms does not affect this; the Fourier magnitude is exp(−c/t). These give the uniform point-mass bound. For the full total, the third-moment estimate gives the centered Gaussian limit on θ=x/σ; dominated Fourier integration gives the claimed asymptotic at its mean.

## Upper bound by all possible initial arities

A carry surviving h rounds has a [witness path](https://github.com/eliottcassidy2000/math/blob/004d6540cbdcd9ec7f0885aada428ecddcb74590/research/gauss-marked-tower-one-tag-spectrum-and-carry-path-count.md): a source of weight w with multiplicity a>=2, then h−1 specified parked types of weights aw, 2aw, ..., 2^(h−2)aw, each of multiplicity one. Put y=taw2^(h−2). Ignoring the source probability, the parked product is bounded by
    2^(−(h−1)(h−2)/2) y^(h−1) exp(−y).
For b>0, the sum of (bw)^(h−1) exp(−bw) over all types of weight w is at most O(b^−ρ)exp(O(h log(h+1))). Indeed integrate against the counting function O(w^ρ) by parts on either side of the maximum of the kernel. The gamma integral and the contribution of its maximum both have the displayed bound. Sum this with b=ta2^(h−2) over a>=2, using Σa^−ρ<∞. The expected number of witnesses is bounded above by

    exp(ρ log(1/t) − (log 2) h²/2 + O(h log(h+1))).

Conditioning on the exact total changes each witness probability by at most an absolute constant, by the uniform removed-type local estimate. Thus above (1+ε)sqrt(2ρ log_2(1/t)) there is no witness with probability tending to one.

## Lower bound by disjoint binary chains

Pick source types whose first entry is not 2 and with weights in [W,2W], W=1/(t 2^h). For the heights under consideration W tends to infinity. There are ≍W^ρ such types, since types starting with 2 have the same counting function at half scale. For each source take a=2 and the corresponding parked chain. Different source cores have disjoint paths, hence independent witnesses. The geometric probability for the source multiplicity two is ≍2^−h; along its parked chain the probabilities are bounded below by c·2^(i−h) for weights 2^i w, i=1,...,h−1. Consequently the log of the expected number of these independent witnesses is at least

    ρ log(1/t) − (log 2) h²/2 − O(h).

Below (1−ε)sqrt(2ρ log_2(1/t)) this number grows as a positive power of 1/t. The probability of missing every witness is exponentially small in that power. It therefore still tends to zero after division by the polynomially small probability of total n. Combining the two bounds and converting t to n proves the limit. This does not give a bounded-window or extremal law for the height fluctuations.
