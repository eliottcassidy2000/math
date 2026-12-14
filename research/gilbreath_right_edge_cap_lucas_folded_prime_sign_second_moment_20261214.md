# What prime-sign evidence would fund the terminal gap cap?

The [suffix-mass envelope](https://github.com/eliottcassidy2000/math/blob/f9709104ff4ac250a0115092011b2add5dc82baf/research/gilbreath_terminal_fold_exact_suffix_mass_envelope_20261214.md) gives a deterministic route: count right-edge drivers equal to 2 mod 4 near the end. Here is the exact prime-label statistic for a dyadic block of that count, a second-moment target, and a countermodel showing why fixed-order independence or ordinary word frequencies do not settle it.

## The full dyadic block is a zeta transform of disjoint parity lanes

Index primes p_0=2, p_1=3, … and set b_j=(p_j−1)/2 mod 2 for j≥1. At prospective wall depth n, the interior right-edge drivers are A_t=y(t,n−1−t), 0≤t≤n−2, using only primes through p_n. Write k=t+1, so one extra Pascal difference accounts for the conversion from a prime label to a half-gap. Then

    A_(k−1)/2 mod 2 = ⊕_{v⊆k} b_(n−v),

where subset means bitwise submask. The reason is that all affected cells here are on the even side of the wall, so the absolute difference divided by 2 reduces to the ordinary XOR difference.

Take L=2^b with n≥2L, write n=(h+1)L+r with 0≤r<L, and use k=hL+u, 0≤u<L. This is a complete dyadic block of order addresses in the last L+r (fewer than 2L). Lucas splits it exactly:

    lane(v) = ⊕_{q⊆h} b_(n−qL−v),                0≤v<L,
    a(u) = A_(hL+u−1)/2 mod 2 = ⊕_{v⊆u} lane(v).

Different lanes are disjoint and each has m=2^popcount(h) labels. The Boolean zeta transform on b bits is invertible. The parity process uses no sign assumptions about actual folds. At power-of-two n with L dividing n, all high-address blocks are used and m=n/L.

## Changing the cap question into one Walsh energy

Set X_u=(−1)^a(u), Z=Σ_u X_u and W=(L−Z)/2. W counts the 2-mod-4 drivers in the chosen block. These drivers contribute at least 2W units of mass. Let G bound both the original prefix gaps and the next trial gap. If G≤2+2W, then every driver **before** the block passes the suffix-mass dominance check: its height is bounded by the prior maximum gap, and the whole block lies later. The trial input is covered too. The only remaining quantitative inequalities are those on the final <2L drivers, using the actual later mass or the corresponding later binary count. If those inequalities hold and the old wall is 1, the same suffix-mass envelope gives new wall 1. This splits the proof into a cap, a parity mass check, and a short exact height check; no one part proves the other two.

Average over any finite collection of endpoints for which L is fixed. The exact second moment is

    E Z² = L + 2 Σ_{u<v} E[ X_u X_v ].

For 0<δ≤1 and G≤(1−δ)L+2, the fraction where the block cannot fund G is at most E Z²/(δ²L²). Thus E Z²=o(L²) gives a density-one funding statement, conditional on obtaining that analytic estimate for the actual prime labels. This is not a uniform-in-endpoint bound. It is a specific alternative to assuming i.i.d. signs.

For each endpoint the two-driver product is the prime-label character indexed by the symmetric difference of the two submask sets. Its size is

    m · (2^popcount(u) + 2^popcount(v) − 2·2^popcount(u&v)),

at least m, with equality for u=0,v=1. These are therefore not ordinary low-order prime-sign correlations. At power-of-two n with L of logarithmic size they already involve n/L labels. The [Lemke Oliver–Soundararajan fixed-pattern framework](https://arxiv.org/abs/1603.03720) does not itself give these growing-mask estimates.

## Two exact controls that separate independence from the needed evidence

1. For independent fair input labels, the disjoint lanes are independent fair bits and therefore so are the L driver bits. W is exactly binomial. But for any prescribed driver word, conditioning the fair labels on it preserves **every** (m−1)-wise marginal of the input: invert the zeta transform, leaving only one parity restriction per disjoint m-set, and at least one free bit in every lane meeting any tested set of fewer than m labels. In particular those marginals can all stay fair while W is forced to zero.
2. There is even a single **normal binary label tape** (every fixed finite word has its fair limiting frequency) whose last polylogarithmic driver block has W=0 at infinitely many dyadic endpoints. Start with any normal tape and take n_j=2^(2^j), L_j=2^(2j) for j≥2. At endpoint n_j set each lane parity to zero by editing at most one label in its newest L_j addresses; every lane has one representative there. The block does not touch any earlier endpoint, so earlier constraints survive. The union of editable addresses has density zero, since its prefix count is bounded by the sum of the L_j up to the most recent block. A fixed word of length r can be affected at at most r starts per edit, so normality survives. They can even be realized as residues of an increasing integer tape starting 2,3,5: fix the first two odd labels accordingly, and subsequently take gap 2 for a label switch and 4 otherwise. The first wall stays 1 and after the first row the entire even tail is in {0,2}, so every wall height remains 1. These are not prime realizations. The example defeats this particular *recent-block* budget, not necessarily the exact radius using every earlier driver.

## Actual-prime calibration, not an estimate

Through depth 16,384 use L=256 and n=4096,…,16384. The direct integer-array bits and the lane formula agree at all 3,145,984 tested positions. Block weights range from 94 to 158, with mean 128.1200. The average Z² is 256.9215 (fair-bit value 256), so the signed mean pair correlation over endpoints and pairs is 0.00001412. All 12,289 blocks funded the preceding historical gap record and the even floor of log²(p_n); all final <2L driver inequalities passed. None of these data constitutes independence for true prime signs or a bound on their true next gap.

Replay: form each actual prefix's right-edge array by A_new[0]=p_(n+1)−p_n and A_new[t+1]=|A_new[t]−A_old[t]|. At each n form each lane by XOR over the submasks of h and apply the usual in-place zeta transform; compare output u to (A_old[hL+u−1]/2) mod 2. Sum W and (L−2W)². Compare 2+2W with the historical maximum and the stated cap, and scan the last <2L drivers from right to left for the remaining mass checks.
