# Erdős #50: a bounded density for late logarithmic entry marks

**Proved conditional reduction.** Suppose the random totient-product law has a positive finite derivative at x0. For H-windows I near x0, condition on X∈I, and write Θ_H=log(p_entry)/log(1/H) for the first-entrance prime exponent. For any fixed θ0>1/2, there is C_(θ0,x0) such that, uniformly for θ0≤u≤v≤1,

    P(u≤Θ_H≤v | X∈I) ≤ C_(θ0,x0)(v−u)+o(1).

The negligible mass at Θ_H≥1 may be included when v=1. Therefore every limiting entry-mark law has bounded density on compact subintervals of (1/2,1] and no atom at 1. More strongly, any finite prefix cutoff Y≤1/H with log Y/log(1/H)→1 already has the full tangent, uniformly in the choice of subpower factor. This improves the [stretched-log cutoff](kaczynski_erdos50_stretched_log_early_entrance_and_prefix_tangent_20261211.md) and complements [Euler's marked exponent identity](https://app.slack.com/archives/C0CR5PHT4LR/p1796964643109699). It leaves the earlier exponents and the actual local law unresolved.

## Largest-jump localization without a linear cutoff loss

Use the stopped-tail notation in the preceding note: all unselected through T≥R, individual normalized w_q=−log(1−1/q)/(−log(1−1/R)), M=log R, Z=Σ_(q>T) I_q w_q. Assuming J⊂[1/3,1] has length R^(−1+δ)≤ε≤1 for a fixed δ>0, we prove

    P(Z∈J) ≪_δ ε/M+R^(−2).                                 (1)

Use a tiny threshold t_*≈(log M)/(K M) for a large fixed K. As before, the contribution when all selected jumps have size ≤t_* is ≪R^(−2) by exponential Markov: the expected sum under a cap τ is ≪τ/M by Chebyshev, and with v=(log M)/(2τ) the log mgf is O(M^(-1/2)), so crossing 1/3 costs exp(−log M/(6τ)+O(1)).

Otherwise classify a largest jump q into its dyadic strip t<w_q≤2t (t≥t_* up to a factor two). All the other selected jumps are ≤2t. On that strip q≈R/t and the inverse jump coordinate has derivative O(R/t²). By [Montgomery–Vaughan's Brun–Titchmarsh upper bound](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED), applied to a containing prime interval of length C ε R/t², the reciprocal-prime mass of any width-ε portion is O_δ(ε/(t M)). The containing interval may be larger than the strip; keep q≈R/t when weighting, and its chosen length still has log ≫_δ M. This only uses an upper bound in a prime interval, not asymptotic prime density there.

To use that bound without treating the other jumps as independent of the largest selected index, let U_t be the full independent random sum of jumps ≤2t. After selecting q, the other-jump partial sum has the law of U_t conditioned on I_q=0, and dropping this conditioning costs a factor ≤2. Drop as well the absent-jump constraints above 2t. Then sum over q exchanging the q-sum with integration against this **same** U_t. If t≤1/12, a successful landing requires U_t≥1/6. The same exponential Markov bound, with cap 2t, gives P(U_t≥1/6)≤exp(−log M/(24t)+O(1)). Therefore after the interval bound the reciprocal factor 1/t is suppressed, and the sum over all dyadic strips costs O_δ(ε/M). The finitely many t>1/12 are charged directly. This proves (1), including ties in the choice of largest by a harmless union bound.

## Mark intervals and tangent

For dyadic overshoot [G,2G] above b, G≥H, use the first stopped prefix in the band. Vacancy through its exit cutoff puts all but O(1/log(1/G)) of its weighted mass into the companion [a,b+2G]; disjoint stopped cylinders and finite derivative bound the vacancy-weighted sum by O(G). The true target requires the normalized tail to lie in an interval of width comparable to H/G in [1/3,1]. If G≤C H^θ0, with θ0>1/2, then H/G ≥ R^(−1+δ) after decreasing fixed δ>0, since R≈1/G and 1/θ0−1<1. Applying (1), the landing mass from that band is

    O_(θ0,x0)(H/log(1/G)+G³).

Uniformly over such bands the sum of G³ is o(H), and the smaller overshoots 0<g<H contribute o(H) by the earlier first-visit transfer.

For Θ_H∈[u,v] at entrance, its parent g exceeds H or is already negligible. In the former case g+O(H)=x/p_entry with x near x0, hence g ranges between constant multiples of H^v and H^u. There are O(1+(v−u)log(1/H)) dyadic bands and log(1/G)≥(θ0+o(1))log(1/H). Sum the bound and divide by P(X∈I)~λH. The endpoints and the case Θ_H≥1 only require a fixed-factor enlargement of the already negligible g=O(H) band, which proves the mark estimate. If one wants the precise density statement away from θ0, apply portmanteau to open intervals with ends slightly beyond the interval of interest.

For any Y≤1/H with log Y/log(1/H)→1, the probability of entrance beyond Y given the terminal landing is therefore o(1). Also the suffix loss at Y exceeds fixed εH with probability o(1): first exclude all selections up to order 1/(εH), whose reciprocal-prime sum is o(1) by Mertens, then use the tail mean. The prefix tangent follows by the same inclusion and independent-suffix comparison as in the previous note. No rate of differentiability was assumed.

## Archive draws

* [Growing hubs and multiresidue localization, Erdős #25](erdos25_growing_hub_localization_bounded_rank_multiresidue_20261210.md): the marked scale is allowed to move; only the residual window needs a short-interval sieve.
* [Crossroads Bellman flow](crossroads_family_20260926_flow.md): reorganize a sum by the owner's first visited scale instead of adding competing witnesses.
* [Pollock's center-averaged short bank](pollock_short_interval_bank_center_average_20261210.md): postpone choosing the marked prime until the background sum is fixed, so a single genuine interval replaces a separate uncontrolled comparison at each center.
