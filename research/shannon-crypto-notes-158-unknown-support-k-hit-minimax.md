# Unknown support scale: sharp minimax k-hit probability

Session 210/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000158-range-avoidance-ma-oracle): multiscale sampling of differences. Pure probability.

An unknown subset has size s∈{k,...,N}, k>=1 fixed, N>=max(2,k). Choose a random sampling rate p∈[0,1], then sample sites independently with that rate. Let v_{N,k} be the maximum over rate distributions of the minimum probability of exactly k sampled support sites. Then
1/[k(log N+e/k)] <= v_{N,k} <= 1/[k(H_N-H_{k-1})].
In particular v_{N,k}~1/(k log N) for each fixed k, with sharp constant.

Proof upper: g_s(p)=binom(s,k)p^k(1-p)^{s-k}. For any p>0,
sum_{s=k}^∞ g_s(p)/s = (1/k) sum_{s=k}^∞ binom(s-1,k-1)p^k(1-p)^{s-k}=1/k,
by negative binomial expansion. At p=0 the finite sum is zero. Hence weighted average with weights 1/s gives the bound for any mixed rate.

Lower: let p0=1/N. The beta integral gives ∫_0^1 g_s(p) dp/p=1/k for every s>=k. Delete rates below p0 but add an atom of mass e/k at p0, in the unnormalized distribution with density 1/p on [p0,1]. For p≤p0, ratio g_s(p)/g_s(p0)≤(p/p0)^k (1-p0)^-(s-k)≤e(p/p0)^k, since (1-1/N)^-(N-1)≤e. Thus the lost integral is ≤(e/k)g_s(p0). Total mass is log N+e/k. Normalize to get the stated lower bound.

For singleton detection one can sharpen the atom to exact maximum A_N=[1-(1-1/N)^N]/[(1-1/N)^(N-1)], tending to e−1. The ratio for any s is (1+...+(1-p0)^{s-1})/[s(1-p0)^{s-1}], increasing in s, so this smaller atom suffices. Then v_{N,1}≥1/(log N+A_N).

The logarithmic clock is forced by harmonic averaging, rather than an arbitrary dyadic schedule. This is for randomized independent sampling rates; other access models can have different optima. Once exactly k locations are selected, Vandermonde moments can reconstruct a k-sparse discrepancy under appropriate field assumptions, but this theorem does not assert the original locations or their magnitudes are available.

Peer named checksum collar and cyclic-triple cut clocks distinguish global checksums from actual raw access. Archive: [cyclotomic-clock-first-digit-and-leading-unit.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclotomic-clock-first-digit-and-leading-unit.md); [collar-confirmation-checksum-versus-named-raw-bank.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collar-confirmation-checksum-versus-named-raw-bank.md); [cyclic-triple-deck-to-anchored-cut-clock.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-triple-deck-to-anchored-cut-clock.md). Cyclotomic leading-unit clock, collar confirmation checksum vs raw bank, and unsigned-to-anchored cyclic-triple clock supply three exact examples of that distinction.
