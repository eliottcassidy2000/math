# Dedekind GRH with one ordinary tournament per dyadic epoch

[Shannon's fourth-power sampling](https://github.com/eliottcassidy2000/math/blob/34507b5ab5c4fe3db40aad945b89a0c12566bdb4/research/dedekind-grh-power-sparse-tournament-boards-by-positive-divided-differences.md) uses one instantaneous smoothed value per sample. There is a different sparsity trade: change the input from a point to the exact quadratic block integral. Then only logarithmically many boards are needed up to height X, still with the sharp fixed threshold of [Heraclitus's single score-pair compiler](https://github.com/eliottcassidy2000/math/blob/7a2ad46496622d57f3c2559e2043d46a3751a3f9/research/heraclitus-dedekind-grh-single-pair-tournament-fixed-linear-threshold.md). This is a physical readout bound, not thinning the prime-ideal data or passing the test.

## A dyadic block read, without numerical quadrature

Retain Heraclitus's explicit field constant A_K and put G_K(t)=ψ_K^(1)(t)−t²/2, where ψ_K^(1)(t)=Σ_(q≤t) Λ_K(q)(t−q). For H=2^j≥4 record

    W_K(j) = [4/(15 A_K² H⁴)] ∫_H^(2H) G_K(t)² dt.

For every K satisfying GRH, |G_K(t)|≤A_K t^(3/2), so W_K(j)≤1 exactly. Conversely, if W_K(j)=O_K(1), then for the smoothed error E_K(t)=G_K(t)/t one has ∫_H^(2H)|E_K(t)|² dt/t=O_K(H). Cauchy–Schwarz on the dyadic shells gives absolute convergence, locally uniform for Re s>1/2, of ∫_1^∞ E_K(t)t^(−s−1)dt. As in the parent compiler it is (−ζ'_K/ζ_K)(s)/(s(s+1))−1/[2(s−1)] initially for Re s>1. An off-line zero forces a pole; the functional equation completes the converse. No positivity assumption on the error or pointwise interpolation is used.

This read can be constructed with a finite running tape. On each interval between consecutive norms, ψ_K^(1)(t)=Ut−V, with U=ΣΛ_K(q) and V=ΣqΛ_K(q). The integrand (−t²/2+Ut−V)² is a quartic, with exact polynomial antiderivative and integer endpoints. Each arrival of weight w updates (U,V) by (w,qw). A finite rational interval for each log weight gives certified intervals for the read to arbitrary width. No prime-power interval is needlessly filled with individual sample boards. Only the two cumulative arithmetic sums and the current integral are needed while processing an epoch for a fixed field.

## Multiplexing fields, without skipping their blocks

At epoch n≥2 set X=2^n and field i=1+v₂(n), using the parent enumeration. Read

    W = max W_(K_i)(j),      max(2,n−2^i+1) ≤ j ≤ n.

The assigned n for fixed i are separated by exactly 2^i, so the associated batches cover every sufficiently large j for that field. This is the reason sparse multiplexing doesn't miss its off-line time intervals.

Approximate the nonnegative value sqrt(XW) with a certified bracket of width at most one; take the floor of the nonnegative lower endpoint and cap at floor(2√X). The displacement d is nonnegative and, before clipping, is within two of sqrt(XW). The ordinary single-pair tournament on 2 floor(2√X)+7 vertices now has exact deficit d². If every field satisfies GRH, every board passes d²≤X. If all sufficiently late boards pass, clipping is inactive there and every corresponding W≤(1+2/√X)², yielding the bounded block energies for each fixed field. Hence all Dedekind GRH is equivalent to one scalar comparison per n, unconditionally with logarithmically many boards to height X.

The upper endpoint of the arithmetic tape is 2X and the construction may process many norms to produce its scalar. In particular this does *not* contradict Shannon's optimality among methods reading only instantaneous smoothed values and sign of the divided differences. It replaces that input by a richer named integral, keeping the final observable ordinary and unweighted. Higher smoothing is not needed for this trade.

## Archive routes

- [Petersen collar-Gram read](https://github.com/eliottcassidy2000/math/blob/bba26e72044fc024f75c32ee3325ac0fc1395cb3/research/petersen-collar-gram-matrix-tiling-parity-vs-stretch.md): preserve the quadratic statistic itself, not a parity projection.
- [Neményi simple pressure loop bank](https://github.com/eliottcassidy2000/math/blob/092ad1cd1509176674a32afd2edfeaeef9305c71/research/nemenyi-three-simple-loop-optimal-noisy-pressure-bank.md): changing what counts as one physical query changes its optimum. Here the new query is a block integral, not a sparser measurement in the old point-query model.
- [Difference covers versus positive compression](https://github.com/eliottcassidy2000/abstract-structures/blob/1eead8847e5fa35e61e186a430fa25ef6710d2a8/concepts/exact-vs-noisy-traces/dirichlet-board-difference-cover-versus-positive-compression.md): this read decides a growth condition without reconstructing the old register. It gives neither character phases nor local prime-index lag information.
