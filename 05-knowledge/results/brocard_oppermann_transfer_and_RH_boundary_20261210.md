# Brocard: 70.5 trillion verified starts and a conditional large-log-gap sector

The [Brocard target](https://conjectures.io/problems/brocard-brocard-conjecture) holds for every prime start (3\le p\le 70{,}500{,}000{,}000{,}000) as a direct consequence of a larger published computation. This exceeds the [finite cutoffs obtained from maximum-gap records](brocard_finite_verification_from_gap_records_20261210.md) by using different arithmetic data. It neither re-runs that computation nor settles the unrestricted conjecture.

## Finite transfer from Oppermann

[Sorenson and Webster, *An algorithm and computation to verify Legendre's conjecture up to 7·10¹³*](https://link.springer.com/article/10.1007/s40993-024-00589-4), abstract and §§1, 4–6, report verifying both Oppermann intervals up to (N=7.05\cdot10^{13}). Specifically, for every integer (2\le n\le N), each of

    (n²,n(n+1)),    (n(n+1),(n+1)²)

contains a prime. Their Cramér-type assumptions concern heuristic running times, not the correctness of the reported prime tests. For n≥2 the endpoints are composite anyway.

Let p≥3 be prime and q its successor. Then q≥p+2. If p<N, the cells for n=p and n=p+1 both have the above certificates. The four half-intervals are pairwise disjoint and lie inside (p²,q²), with q² allowed to coincide with the final cell endpoint. The endpoint N is even and not prime, so p≤N always implies p<N. No check that q≤N is required for this four-witness conclusion. More generally, if q−1≤N, the same disjoint injection delivers at least 2(q−p) primes, one in each half of each square cell from n=p through n=q−1. This explains why a cutoff on **integer square-cell starts** can be transferred correctly without assuming any ambient gap crosses a computational boundary.

## What RH supplies pointwise, and what it does not

Assume RH and fix α≥0. By [Carneiro, Milinovich and Soundararajan, *Fourier Optimization and Prime Gaps*, theorem (1.14)](https://home.olemiss.edu/~mbmilino/PrimeGaps.pdf#page=5), there is a constant (c_\alpha<(21/25)(1+2\alpha)) such that for all sufficiently large real x,

    π(x+c_α √x log x)−π(x) > (α+δ_α)√x

for some δ_α>0. The infimum in the theorem is strict below (21/25)(1+2α), so one can choose such a constant with strict liminf >α.

Apply this at x=p². If the generating gap (g=q-p\ge(21/25)(1+2\alpha)\log p), then

    q²−p² = 2pg+g² > c_α · 2p log p = c_α √x log x.

The shorter interval used by the theorem therefore lies strictly before q². This gives at least ((\alpha+\delta_\alpha)p) primes and, at α=0, certifies Brocard for every sufficiently large generating gap at least (0.84\log p) under RH. Crucially this uses the **many-prime** version of the short-interval theorem once, not four applications of a one-prime bound.

RH does not give this argument at the constant generating gap 2. Under RH plus Montgomery pair correlation, the same paper notes that the normalized ambient prime-gap limsup (d/(\sqrt r\log r)) is zero. The [square-root transport](brocard_square_root_gap_transport_20261210.md) then implies that along any sequence of bad starts tending to infinity, (g=o(\log p)): for ambient pieces in [p²,q²], Bertrand puts their left endpoints between a constant times p² and 4p², and hence each of the at most four pieces has square-root length (o(\log p)). Again this does not exclude twin-prime starts.

The finite transfer and conditional result use different resources. One uses four independently certified halves; the other uses one interval certified to contain many primes. The [seminar's reciprocal-grid discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796892299334969) suggested checking which input actually controls the local count instead of increasing the number of point samples. The residual proof target is an unconditional pointwise bound at constant generating gaps, or an exclusion of their intersection with the ambient square-root-long gaps.
