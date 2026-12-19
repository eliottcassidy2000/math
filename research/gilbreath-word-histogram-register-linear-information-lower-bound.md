# Exact first-cooling registers still lose nearly one bit per site after all short word histograms

Combine the [explicit short-word alias](https://github.com/eliottcassidy2000/math/blob/087cdcfb95003eaccb25ee9e3390b1b039b7d650/research/gilbreath-bounded-window-histogram-arbitrarily-late-cooling-alias.md) with [Riemann's first-cooling observability](https://github.com/eliottcassidy2000/math/blob/1da0de113e9b5b523fd2e28127db524c7123402b/research/riemann-gilbreath-first-cooling-observability-two-appends.md). Fix m≥2 and word width W. At length n, there is a single combined summary (full mod-m row, hot mask, unique marked maximum, apex, all contiguous exact word histograms through width W) compatible with at least
```
2^(n−2)/(n+1)^(Σ_(j=1)^W 4^j)
```
different fronts with height bounded by 3+2m. Their first-cooling response functions for one arbitrary positive append are all distinct. Therefore a register that answers this query correctly after seeing an append of unknown size needs n−O_W(log n) additional bits in the worst case. This is an information lower bound in the synthetic model, not an asymptotic assertion about primes.

**Counting the shared summary.** Give the front a fixed leading maximum 3+2m, a fixed trailing hot apex 3, and let the n−2 internal entries independently choose between 2 and 2+2m. All are hot, the entire residue tape is fixed, and the alphabet has at most four symbols. At each width j the histogram has at most 4^j coordinates, each taking at most n+1 values. Pigeonhole the 2^(n−2) possibilities over these histograms.

**The query sees every missing bit, if it can choose the append.** For an all-hot front x, put S_i=x₀+⋯+x_i and let d(h) be the first cooled old depth for append h. If h=S_i+1, the sweep keeps taking ordinary differences through i; each earlier output is ≥1+x_i≥3, and the output after x_i is 1. Hence d(h)=i. If h>S_i+1, ordinary subtraction still applies through i and gives outputs >1 there, so d(h)≠i. Thus the largest h with d(h)=i is exactly S_i+1. Recovering all these maxima recovers the front from differences. This is separation by the *function of the one append*, not a claim that one fixed half-gap reads n bits. A fixed report d(h) has only n+1 possibilities.

The explicit construction gives an arbitrarily large discrepancy using one small common chosen append. The pigeonhole result instead prices all exact one-append response functions in the same summary class.
