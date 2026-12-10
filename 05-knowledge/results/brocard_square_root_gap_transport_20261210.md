# Brocard exceptions transport into the weighted square-root prime-gap tail

This improves the [previous logarithmic exception bound](brocard_gap_conditioned_exception_bound_20261210.md) on the same open [Brocard target](https://conjectures.io/problems/brocard-brocard-conjecture). With Järviniemi's published-on-arXiv long-gap estimate as input, for every ε>0,

    #{bad p∈[R,2R] with p⁺−p≥D} ≪_ε R^(7/50+ε)/D   (D≥2),

where bad means at most three primes between p² and (p⁺)². In particular #{bad p≤R} ≪_ε R^(7/50+ε). The same transfer with Heath-Brown's journal theorem gives exponent 1/5+ε. Neither conclusion rules out infinitely many exceptions.

## A deterministic charge that includes twin-prime starts

Call an ambient gap (r,r⁺) long when r⁺−r≥√r. Let p≥3, q=p⁺ and g=q−p≥2. Partition [p²,q²] at its internal primes. If p is bad there are at most four pieces. Every piece lies in the closure of an ambient gap, possibly truncated at a square endpoint.

If an ambient gap is short, its entire increment in square-root coordinates is strictly less than 1/2, because

    √(r+√r) < √r+1/2.

Every short piece has increment strictly less than 1/2 as well. Since the total square-root increment is exactly g≥2, four short pieces cannot suffice: there is a long piece, and there are at most three short pieces. The combined square-root increment on the long pieces is therefore at least g−3/2. For every piece [s,t] inside the square interval,

    t−s = (√t−√s)(√t+√s) ≥ 2p(√t−√s).

It follows that at least 2p(g−3/2) of ordinary interval length belongs to long prime gaps. This handles the twin generating gap g=2; a crude bound by the longest ordinary piece does not quite match the local threshold √r at its actual left endpoint.

The open square intervals for distinct starts p are disjoint. Let

    T(X)=Σ_(r≤X prime, r⁺−r≥√r) (r⁺−r).

By Bertrand's postulate q<2p, so for p≤R all ambient left endpoints of charged pieces are ≤4R². Counting each piece by its length, not once per ambient gap, gives the exact aggregate comparison

    Σ_(3≤p≤R bad) 2p(p⁺−p−3/2) ≤ T(4R²).

No disjointness of the ambient gaps chosen by different starts is assumed; only the charged subintervals inside them are disjoint.

## Insert the known analytic tail

[Olli Järviniemi, *On large differences between consecutive primes*, Theorem 1.1](https://arxiv.org/abs/2212.10965) bounds the sum of gaps at least √X with left endpoints r in [X,2X] by O_ε(X^(0.57+ε)). For r in that shell, the condition r⁺−r≥√r implies the theorem's condition. Dyadic summation gives T(X) ≪_ε X^(0.57+ε). Independently, [Roger Heath-Brown, *The Differences Between Consecutive Primes, V*](https://academic.oup.com/imrn/article/2021/22/17514/5676434) gives T(X) ≪_ε X^(3/5+ε).

On a shell p∈[R,2R] with g≥D≥2, each term charges at least 2R(D−3/2)≥RD/2. Apply the inequality with starts up to 2R and divide by RD. Renaming ε gives the claimed exponent 2·0.57−1=7/50, or 2·(3/5)−1=1/5 with Heath-Brown. Sum the shell bounds with D=2 for the global statement.

The same deterministic test can be read from the ambient long-gap list alone: a square interval meeting no long gap is automatically certified, regardless of what happens between the surrounding short prime knots. What remains is to control how the genuine long-gap locations intersect consecutive *prime* squares, rather than to bound their total length across all locations. Distinguishing the threshold on the actual left knot was prompted by the [seminar's sparse prime-grid discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796892084967599). The exact number four here is what forces a failure to use at least one long gap; for a higher prime-count target the same cutoff need not work for twin generating starts.
