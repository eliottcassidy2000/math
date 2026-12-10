# Erdős #25: the Haar exponential rate for unordered transversal banks

**PROVED (uniform, no ordering).** Let a finite block have \(r\) nonempty banks of tagged prime powers, with one residue at each power and no prime used twice anywhere in the block. Include all CRT transversals, one choice per bank, activated at their full products. The reciprocal mass of each bank is at least \(a>0\); there is no upper bound. If \(\beta\) is the exact Haar probability that every bank has a hit, then for every cutoff \(X\ge1\),
\[
 \frac{\#\{n\le X:\text{an activated transversal hits }n\}}{X}
 \le \beta\exp\! \left(O_a\left(\frac{r\log\log(3r)}{\log(2r)}\right)\right).
\tag{1}
\]
The constants are independent of every tag and bank, including interleaving, cardinality and exponents. Since the fraction tends to \(\beta\) for a fixed block, (1) pins down the exponential rate of its worst integer exposure as the rank increases whenever \(\beta\) is exponentially small.

This sharpens [Ramanujan's unordered exponential bound](erdos25_transversal_banks_uniform_activated_tail_20261210.md); in place of sampling a fixed positive fraction of banks it first isolates very rare witnesses using many large powers. The [bounded-interleaving bound](erdos25_ordered_transversal_bank_sieve_erdos_20261210.md) still gives a stronger constant-factor estimate in its class. The full-product activation here is essential to the proof.

## Proof

For bank \(i\), let \(\alpha_i=1-\prod_{q\in D_i}(1-1/q)\), so \(\beta=\prod_i\alpha_i\) and \(\alpha_i\ge\delta=1-e^{-a}\). We work for sufficiently large \(r\) in terms of \(a\); the finitely many lower ranks follow from \(\beta\ge\delta^r\) and the trivial count. If there are any hits by \(X\), then \(X\ge(r+1)!\), since a witnessing product contains \(r\) distinct integers at least 2.

Pick an odd \(L\) with \(40\log r\le L\le40\log r+2\), and set \(Y=X^{1/(2r L)}\). Set \(H=\lceil B r/\log r\rceil\), with \(B=4(1+|\log\delta|)\); for sufficiently large \(r\), \(1\le H<r\). A large tag for this estimate has \(Y<q\le X\). The total reciprocal mass of **all** large tags is
\[
 \nu\le \log(2rL)+O(1)=O(\log r).
\]
For \(Y\ge2\) this follows from the [second Mertens theorem](https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/comment-page-2/) and the convergent prime-power tail, since \(\log X/\log Y=2rL\). For \(Y<2\), the same upper bound follows from \(\log X<2rL\log 2\), even counting every tag.

**Exception: many large witnesses.** If an activated witnessing transversal uses at least \(H\) large tags, then \(n\) satisfies a CRT residue modulo their product \(d\) and \(n\ge d\). A tagged progression starting at \(n\ge d\) contains at most \(X/d\) of the integers up to \(X\). Sum this bound over all \(H\)-subsets of large tags, even those that do not use different banks:
\[
 \frac{\#\text{exceptional hits}}{X}\le\frac{\nu^H}{H!}
 \le(e\nu/H)^H
 \le e^{-Br/2}\le\delta^r\le\beta .
\]
The penultimate exponential estimate holds for all sufficiently large \(r\), because \(\log(H/(e\nu))\ge\tfrac12\log r\). There is no \(+1\) error on these terms: the product activation applies to their projected subrule.

**Ordinary hits: all but a few banks are hit below \(Y\).** Every remaining hit has at least \(r-H\) banks with matches at powers \(q\le Y\). Take the union over \(\binom rH\) possible sets \(I\) of \(r-H\) banks. For a fixed \(I\), temporarily discard any bank whose truncated reciprocal mass \(\lambda_i(Y)\) is bigger than \(3\log r\). For each such bank the full \(\alpha_i\ge1-r^{-3}\), so the dropped factors enlarge the comparison by at most \((1-r^{-3})^{-r}\), bounded by a universal constant.

In each remaining bank, put \(N_i(n)=\#\{q\in D_i:q\le Y,\ n\equiv a_q\bmod q\}\). Its odd Bonferroni upper polynomial
\[
 U_i(n)=\sum_{\ell=1}^L (-1)^{\ell+1}\binom{N_i(n)}{\ell}
\]
is nonnegative and majorizes nonemptiness. The next term bounds the slack, and hence
\[
 \mathbb E_{\mathrm{Haar}} U_i\le
 \alpha_i+\frac{(3\log r)^{L+1}}{(L+1)!}\le \alpha_i+r^{-3}.
\]
Use \(k!\ge(k/e)^k\) and \(L\ge40\log r\) for the last bound. Across banks the product means factor. Removing the \(H\) banks outside \(I\) costs at most \(\delta^{-H}\); the product of the individual multiplicative error factors is bounded since \(\alpha_i\ge\delta\). Thus the Haar mean of the product is at most \(C_a\beta\delta^{-H}\).

Expanding that product gives at most \(X^{1/2}\) signed terms, each a single CRT progression: every term uses at most \(rL\) different tags of size at most \(Y\), so its modulus is at most \(X^{1/2}\), and different subsets give different moduli by unique factorization. Each integer count differs from its Haar mean times \(X\) by at most 1. The bound for the fraction of all ordinary hits is therefore
\[
 \binom rH\big(C_a\beta\delta^{-H}+X^{-1/2}\big).
\]
Here \(X^{-1/2}\le((r+1)!)^{-1/2}\le\delta^r\le\beta\) for large \(r\). Combining the two cases gives (1) by \(\binom rH\le(er/H)^H\).

## Consequences and limit

For disjoint blocks (no prime used in two blocks), if the upper bounds in (1) are summable, finite-prefix approximation gives natural density equal to Haar mass. If \(\sum_j\beta_j=\infty\), disjointness gives Haar probability one, and finite prefixes already force natural density one. In particular if each bank has reciprocal mass in \([a,b]\) with \(b<\infty\), summability of \(\sum_j\beta_j^{1-\eta}\) for any fixed \(0<\eta<1\) is sufficient: \(\beta_j\le(1-e^{-2b})^{r_j}\), by \(-\log(1-1/q)\le2/q\). At the normalized hostile example with masses near one and primes much larger than the rank, the exact Haar base is \(1-e^{-1}+o(1)\), with no ordering assumption in (1), despite fractional cover cost at least one for each block with masses at least one.

**Open:** when \(\sum\beta_j<\infty\) but no power of the above kind is summable, even the subexponential loss can be too large. This is not the unrestricted problem. The visible loss in the proof comes from which \(H\) banks are omitted, not from CRT rounding or the initial large-witness estimate.
