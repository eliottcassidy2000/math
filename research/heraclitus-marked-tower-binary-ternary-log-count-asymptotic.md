# Binary versus ternary starts are exponentially separated in the dyadic band

The [exact dyadic-band census](https://github.com/eliottcassidy2000/math/blob/e15fb9173ac8de3ac82a03d46f7ab2436fd574a7/research/hardy-marked-tower-one-tag-height-gaps-and-census.md) and [independent classification](https://github.com/eliottcassidy2000/math/blob/c6177def7ed0aea3d232ae6f01e2cf93e1963776/research/marked-permutation-tower-one-tag-dyadic-band-classification.md) leave two possible long starts for a one-tag tower of top height h. The binary seed costs 2^h and the ternary seed costs (3/2)2^h. Count initial nested banks as **unlabelled multisets of ordered arity lists**, not as labelled set partitions or uniform ordinary integer partitions.

Let ρ>1 solve ζ(ρ)=2, let β=ρ/(1+ρ), and set

    C = 1/[−ρ ζ′(ρ)],
    A = C Γ(1+ρ) ζ(1+ρ),
    K = (1+ρ) A^(1/(1+ρ)) ρ^(−ρ/(1+ρ)).

**Result.** If L_h/2^h→λ with 3/2<λ<2, and N₂,N₃ count the height-h starts in the two families at exactly L_h leaves, then

    log(N₃/N₂) =
      −K [(λ−1)^β − (λ−3/2)^β] · 2^(hβ) + o(2^(hβ)).

Both counts grow as stretched exponentials, but a uniform maximum-height nested bank is overwhelmingly binary-seeded. The result concerns the finite marked class, not arbitrary automorphism towers.

## Why the catalogs have the same exponential rate

A part of weight n is an ordered factorization of n into factors at least two (one factor gives the one-entry arity list). The two padding catalogs each delete the empty list and at most one list at each member of a geometric sequence of weights (powers of two, or three times powers of two, respectively). The relevant ordinary generating function is F(z)=∏_{m≥2}(1−z^m)^(−b_m), with b_m counting allowed types of weight m. For either catalog

    Σ_{m≤x} b_m ~ C x^ρ,

by [Hwang's ordered-factorization paper](https://www.sciencedirect.com/science/article/pii/S0022314X99924678), using the Kalmár main term; the removed O(log x) types do not affect it. In Dirichlet-series terms the unrestricted series is 1/(2−ζ(s)), with residue −1/ζ′(ρ) at ρ. Every integer weight m≥4 still has an allowed one-entry list in both catalogs.

For completeness the elementary passage to the logarithmic coefficient asymptotic is as follows. For t↓0 the Laplace transform of the type census is asymptotic to CΓ(1+ρ)t^(−ρ). Expand the log-product in powers of e^(−tm) and sum over repetitions, obtaining log F(e^(−t))~At^(−ρ), dominated by the summable repetition weights j^(−1−ρ). Under Boltzmann weighting by e^(−t times total weight), the mean size is asymptotic to ρAt^(−ρ−1) and the variance is O(t^(−ρ−2)); the same Laplace estimate with m and m² inserted proves these claims. Thus the relative fluctuations tend to zero.

Writing p(n)=[z^n]F(z), the upper bound p(n)≤F(e^(−t))e^(tn) with t=(ρA/n)^(1/(1+ρ)) gives log p(n)≤(K+o(1))n^β. For the lower bound, fix a small δ>0 and choose t with asymptotic mean (1−δ)n. With probability tending to one the size lies between (1−2δ)n and (1−δ/2)n. Each bank there can be padded to **exactly** n by adding the allowed one-entry list of its missing size, and any output has at most n preimages (choose the removed size; the designated list of that size is fixed). The number in the size interval is at least F(e^(−t)) exp(t(1−2δ)n)(1−o(1)). Divide by n and then send δ↓0 to obtain log p(n)~K n^β. This padding argument deliberately proves a coefficient result, not just a cumulative count.

Finally the two positive residual budgets are L_h−2^h and L_h−3·2^(h−1). Insert them into the common logarithmic rate and subtract. The extra flexibility of the ternary padding catalog does not change that rate, whereas its larger seed expense does.
