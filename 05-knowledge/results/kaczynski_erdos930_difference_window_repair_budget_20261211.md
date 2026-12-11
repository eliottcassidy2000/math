# Erdős #930: charge an interfering prime to a difference window

A product-height bound for all the other blocks is not necessary in
Gauss's [dominant-block valuation-one region](gauss_erdos930_logarithmic_repair_budget_cubic_threshold_20261211.md).
There is a second deterministic budget using the relative placement
of the blocks. The blocks here are pairwise disjoint sets of consecutive
positive integers.

Let \(I=[Y-H+1,Y]\) be the chosen block, with \(H\) in the range of
Gauss's valuation-one asymptotic. Partition the other blocks into any
subcollection of **near** terms \(S\) and remaining **far** terms \(F\).
Let \(\mathcal D=\{|u-v|:u\in I,v\in S\}\), a set of positive integers,
and put
\[
 \mathcal E=\{p>H:\ p\text{ prime, and some }d\in\mathcal D
                                    \text{ is divisible by }p\}.
\]
If, for any fixed \(\eta>0\),
\[
 \sum_{p\in\mathcal E}\log p+\log\prod_{v\in F}v
 \ \le\ (1-\eta)H\log(Y/H),
\]
the entire product has \(\gg_{\eta,\delta} H\) distinct valuation-one
prime witnesses. For a perfect \(k\)-th power with \(k\ge2\),
this precludes it for **all** \(k\) at once.

Indeed by the valuation-one estimate the chosen block supplies
\((1+o(1))H\log(Y/H)\) logarithmic weight. A prime erased by a near
term divides both that term and one chosen-block term, hence belongs
to the difference bank \(\mathcal E\). A prime erased by a far term
is charged as before to its logarithm in the product of the far terms.
Remove the two charged sets by the union bound. Each surviving prime
weighs at most \(\log Y\), and \(\log(Y/H)\ge \delta\log Y\),
giving the stated count. Excluding the same prime twice is unnecessary.

**A clustered region with no bound on total product height.**
If all terms lie in an interval of diameter \(W\), take all of
them as near terms. Then the first charge is bounded by
\(\theta(W)-\theta(H)\) for \(W\ge H\), or zero if \(W<H\).
In particular the entire product is not a perfect power if
\(W\le(1-\eta)H\log(Y/H)\), using the prime number theorem on the
ordinary initial segment (not on a short interval). Thus a cluster
can have on the order of \(\log(Y/H)\) comparable-length blocks
without paying their product heights. An elementary variant uses
\(\theta(W)\le C W\) with an absolute Chebyshev constant, at the
cost of that constant in the diameter threshold.

For arbitrary windows the exact difference bank is a union charge.
Each other interval contributes one contiguous interval of positive
differences with \(I\), so its possible erased primes can be found by
factoring only this interval or counting primes in its allowed multiples.
This is a deterministic clustered region, not a conclusion for widely
separated blocks of comparable size.
