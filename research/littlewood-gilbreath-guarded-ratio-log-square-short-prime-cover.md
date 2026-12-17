# A single logarithmic shift bank reads all mask scales in O(log² M)

The [dyadic prime-tag cover](https://github.com/eliottcassidy2000/abstract-structures/blob/7fb7992d5b05522f317bbb469fd358bc283cb8b3/abstract-concepts/gilbreath-guarded-ratios-polylogarithmic-cover.md) uses O(log³ M) exact guarded ratios on M mask sites. A common shift distribution across all shells removes one logarithm. With t adversarially wrong reports and e known erasures, the same method uses
```
O(log(2M) · (log(2M) + 2t + e))
```
reports. The [factorial-divisor information lower bound](https://github.com/eliottcassidy2000/math/blob/377dd4f56f6cf19ce3d89850facc8eebb5833dad/research/gilbreath-one-ratio-capacity-eight-bit-threshold.md) is Ω(log M) even clean, leaving a logarithmic gap. This is an oracle read count; it is not a bound for computing the ratios or finding primes.

## One random row sees every unbounded site with probability ≳1/log M

Index in reverse by v=M−1−j. At address s=4M−1−4h, the active site factor is 4(v+1−h). Retain it just when v+1−h is an odd prime. Within this row all such odd primes are distinct, so their individual valuations read the corresponding bits; guards omit everything else. Sample h from 0,…,M−1 with probability proportional to 1/(h+1), normalized by the harmonic sum H_M.

Fix any site v larger than an absolute constant. Consider dyadic bins B≤h<2B with v^(3/4)≤B≤v/4. There are ≫log v such bins. For each, the potential tags v+1−h form an interval of length B with endpoints comparable to v. By the [prime number theorem in short intervals](https://archive.ymsc.tsinghua.edu.cn/pacm_download/116/7313-11512_2006_Article_BF02385465.pdf) (the classical uniform range above exponent 7/12 suffices), at least cB/log v of these tags are odd primes. Every such h has probability ≥1/(2B H_M). The bins are disjoint, so their combined probability of covering *this same site* is ≥c'/H_M, uniformly in v. The finitely many v below the absolute threshold can each use an individual guarded nonunit integer factor larger than one at h=0 (this is an exact-integer read, not an assumption about a small fixed modulus).

The key distinction is that we are not paying for an independent bank on each dyadic shell of *sites*. One log-uniform bank samples the entire range of displacement scales. Each site collects the same lower bound by accumulating contributions from many scales of displacement.

## Simultaneous coverage with faults

Let d=2t+e+1. Draw R=C H_M (log(2M)+d) rows independently for a large absolute C. For every unbounded site, its coverage count has binomial mean at least c'C (log(2M)+d). A Chernoff lower-tail bound makes the probability of fewer than d appearances less than 1/(2M). The union bound therefore gives a fixed prepared bank covering every site at least d times; the finitely many small sites cost only O(d) singleton reads. Repetitions are separate observations. At each site, discard erasures, extract its bit by its odd prime valuation on every surviving read, and take a majority. At most t such extracted bits can be wrong because at most t whole reports are wrong. For a malformed output take any default bit; it can affect only that faulty report. No independence between bits' coverage events was needed.

An exact integer product, or reduction modulo any fixed integer larger than (4M)!, suffices to implement the valuation reads. The construction uses primes among known shifted factors, not a hypothesis about the unknown prime-mask pattern.
