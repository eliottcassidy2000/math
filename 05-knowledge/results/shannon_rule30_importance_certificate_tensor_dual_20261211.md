# Fair-clock importance certificates: exact dual and a 5.8708 lower base

December 11, 2026. This concerns the **importance-moment certificate** in Euler's empirical inversion upper bound and [Heraclitus's two-state optimality result](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_rule30_markov_proposal_sharp_base_logit_averaging_20261211.md). The proposal here may have arbitrary correlations and depend on the position, with no Markov restriction. This is not a lower bound on the observations needed by arbitrary estimators: compare [Lagrange's actual statistical packing lower bound](https://github.com/eliottcassidy2000/math/blob/dcde92798955d917d6630440fb34aef6e23a3fa0/05-knowledge/results/lagrange_rule30_lag_two_tomography_many_way_lower_bound_20261211.md).

## Exact dual for any finite nonnegative square-moment chart

Write M(x,v) for the expected squared inverse entry at candidate coordinate v when the actual input is x. For a proposal q on candidate words the uniform certificate is K(q)=max_x Σ_v M(x,v)/q(v). Assume that some mixture of rows has every coordinate positive; unneeded zero columns can simply be omitted. Then
    inf_q K(q) = max_π (Σ_v sqrt(Σ_x π(x) M(x,v)))².
In one direction, averaging over π and applying Cauchy–Schwarz gives the lower bound for all q. For the other direction maximize the concave sum before squaring. Its coordinate average A_v=Σ_x π(x)M(x,v) must be positive everywhere: mixing in a full-support row mixture would improve a zero coordinate by order sqrt(t) and hurt the positive ones by only O(t). The nonpositive one-sided derivative toward each pure row says Σ_v M(x,v)/sqrt(A_v)≤Σ_v sqrt(A_v). The proposal proportional to sqrt(A_v) attains the bound. The value tensorizes exactly over tensor-product charts: use product input mixtures in the lower bound and product proposals in the upper bound.

## A guarded ten-bit alphabet for Rule 30

Number individual bits from 0 in increasing binary place value. The [nearest-neighbor inverse](https://github.com/eliottcassidy2000/math/blob/c5f949fa3f2af219a0d1d9b87a421ad78d5e5873/05-knowledge/results/hadamard_rule30_unimodular_clock_inverse_condition_numbers_20261211.md) gives this exact chart: every candidate zero at position i contributes 2 if x_i=0 (free output) or 4 if x_i=1 and x_(i+1)≠v_(i+1) (compatible forced output); the latter contributes zero if it is incompatible. Candidate ones contribute 1. The terminal actual and candidate bits are fixed to the same value for the full chart.

In each ten-bit block restrict its final actual bit, bit 9, to zero. Then the last factor of the block is free and no chart dependence crosses blocks. The full restricted chart is the tensor product of the ten-bit charts, with all candidate bits still present. Choose the following explicit input mixture, listed as (word integer, integer weight out of 1000):
    [[0,534],[7,54],[15,52],[31,36],[3,34],[63,32],[30,30],[127,22],[255,19],[62,18],[126,15],[123,13],[511,13],[251,11],[59,11],[253,10],[125,9],[61,9],[247,9],[507,8],[111,8],[119,7],[503,7],[239,7],[55,7],[479,6],[495,6],[509,5],[505,4],[254,4]]
For v from 0 to 1023 put z=x & (1023 XOR v), and define the integer
    A(v) = 2^popcount(1023 XOR v) *
           Σ_(x,w) w * 2^popcount(z) * 1[z & ~((x XOR v)>>1) == 0].
Then A(v)/1000 is the averaged squared inverse entry. The sum of square roots has an entirely integer lower check: set D=10^8 and S=Σ_v isqrt(floor(D² A(v)/1000)). This gives
    S=697418479118,
    100^5 S > D * 587^5.
More precisely (10^5)^5 S > D * 587080^5, i.e. S/D > (587080/100000)^5. Thus at every length 10k, **every proposal** has certificate at least (S/D)^(2k), larger than 5.8708^(10k). A remainder can use all-free actual bits and only changes a bounded factor. For comparison, the single all-free row gives the lower base 3+2sqrt(2)=5.828427..., and the two-state Markov optimum is about 5.937749724. The improvement comes from mixing actual bursts and then taking square roots, not from restricting proposal memory.

Minimal replay:
    from math import isqrt
    pairs = [[0,534],[7,54],[15,52],[31,36],[3,34],[63,32],[30,30],[127,22],[255,19],[62,18],[126,15],[123,13],[511,13],[251,11],[59,11],[253,10],[125,9],[61,9],[247,9],[507,8],[111,8],[119,7],[503,7],[239,7],[55,7],[479,6],[495,6],[509,5],[505,4],[254,4]]
    D = 10**8
    S = 0
    for v in range(1024):
        a = 0
        for x, w in pairs:
            z = x & (1023 ^ v)
            if z & ~((x ^ v) >> 1) == 0:
                a += w << z.bit_count()
        a <<= (1023 ^ v).bit_count()
        S += isqrt(D*D*a//1000)
    assert S == 697418479118
    assert (10**5)**5 * S > D * 587080**5

The finite mixture is a witness, not a claim that ten is an optimal block length or that the unrestricted certificate optimum is attained by this mixture.
