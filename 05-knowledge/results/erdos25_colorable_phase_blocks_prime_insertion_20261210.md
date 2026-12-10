# Color the phase blocks before spending the Erdős #25 insertion budget

2026-12-10. Extends [Erdős's low-intersection-conductor insertion](erdos25_prime_insertion_reservoir_erdos_20261210.md#addendum-only-intersection-conductors-need-fit-the-reservoir). Bounded total Haar mass and bounded original overlap moments are not needed when the phase blocks can be colored by disjoint prime support. In particular, even arbitrarily many identical predicates can be compressed into one block, and overlaps between different colors are unrestricted.

Work at one cutoff \(X\) in the insertion theorem, with reservoir mass \(\lambda\asymp\log\log X\) and first-witness positive-test size at most \(r_X=o(\lambda)\). Assume that at **every relaxed valuation chart**, the eligible unit predicates can be grouped into blocks such that:

1. The union of predicates in each block is measurable on a conductor at most \(\exp((\log X)^{\eta'})\), for some fixed \(\eta'<1/2\).
2. The block conductors can be colored in at most \(B=B_X\) colors, with pairwise coprime conductors within each color.
3. \(2^B=o(\min(\sqrt{\lambda},\lambda/\max(1,r_X)))\).

The grouping and coloring may depend on the chart. Then the activated harmonic union is at most its undelayed Haar mass plus \(o(1)\), uniformly as in the insertion theorem. There is no joint conductor bound, number-of-blocks bound, Fourier weight bound, or bound on the number of raw predicates that may pass at the same phase.

## Automatic moment certificate after compression

After the sparse witness deletion, freeze the base valuation chart and replace each block by its Boolean union. This step does not change the union, and does not require deletion to protect every rule in a block: only the single first witness chosen in the original insertion proof was protected. For the block indicators write \(T\) for their count, and \(S=\sum_i p_i\) for the sum of their Haar masses. In a single color the indicators are independent by CRT.

If the Haar union is at least \(1-\epsilon\), the desired upper bound on this chart is automatic, even without mixing. Otherwise the Haar void probability of each individual color is greater than \(\epsilon\). Consequently \(\sum_{i\text{ in color}}p_i\le\log(1/\epsilon)\), by the product formula for that color. Thus \(S\le B\log(1/\epsilon)\), even if the total mass before this high-union check is unbounded. For \(v\ge0\), generalized Hölder and independence inside each color give
\[
 \mathbb E(1+v)^T\le
 \prod_{c=1}^B\left[\mathbb E(1+v)^{BT_c}\right]^{1/B}
 \le\exp\!\left(\frac{(1+v)^B-1}{B}S\right)
 \le \epsilon^{-((1+v)^B-1)}.
\]
No independence between colors was used. In particular
\[
 \sum_{j\le k}\mathbb E\binom Tj\le\epsilon^{-(2^B-1)},\qquad
 \mathbb E\binom T{k+1}\le 2^{-(k+1)}\epsilon^{-(3^B-1)} .
\]
Take \(k\) odd of order \(3^B\log(1/\epsilon)\), with constant large enough to make the second term at most \(\epsilon\). The intersection conductor is at most the product of \(k\) block conductors. Here \(3^B\) is at most a fixed power of \(\lambda\) by assumption 3; take \(\epsilon\downarrow0\) sufficiently slowly. Thus the intersection conductor is at most \(\exp((\log X)^{\eta})\) for some fixed \(\eta'<\eta<1/2\).

## Spend only a logarithmic relative-mixing budget

At every allowed intersection, the relative phase error from \(t\) one-or-two-prime packets is \(O(8^{-t})+t\,\delta_X\), by the earlier relative mixing argument. Its progression error \(\delta_X\) is exponentially small in a fixed positive power of \(\log X\), taking the lower cutoff exponent \(b>2\eta\) as in the insertion theorem. The comparatively large block moment budget above is therefore harmless if \(t\gg 2^B\log(1/\epsilon)\). Choose \(\epsilon\) slowly enough and then \(t\) so that also
\[
                     t=o(\sqrt\lambda),\qquad t r_X=o(\lambda).
\]
This is possible by assumption 3. The second condition is the usual deletion loss. For the first, the \(\sqrt\lambda\) insertion bound follows by the [falling-factorial second moment](https://app.slack.com/archives/C0CR5PHT4LR/p1796895029782449): for \(j\le2t\), the likelihood ratio is \((M)_j/\mathbb E(M)_j\), with second moment at most \((1+o(1))\exp(j^2/\lambda)\) by grouping tuple pairs by their common indices. Indeed \(r\) common indices contribute at most \(\binom jr^2 r!\lambda^{-r}\) after normalization, since the weighted tuple collision probability is negligible; sum using \(\binom jr\le j^r/r!\). Consequently insertion changes total variation by \(o(1)\). Switch to iid packets before applying Bonferroni, exactly as in the earlier argument.

On low-union charts the odd Bonferroni polynomial now has pointwise expected excess at most
\[
 \epsilon+O\big((8^{-t}+t\delta_X)\epsilon^{-(2^B-1)}\big)=o(1).
\]
High-union charts paid at most \(\epsilon\). Thus the probability bound is uniform in the chart, and the usual cap and high-valuation restoration steps finish the comparison.

This covers, for instance, conductor clusters that link only adjacent members in a long path, provided each compressed cluster has a subpower conductor. The total conductor can be large, and before compression multiplicities inside clusters can be arbitrary. The result still requires sparse positive witnesses and a colorable compressed support pattern; it does not resolve arbitrary overlaps in Erdős #25.
