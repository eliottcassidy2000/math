# A total-span simplex cancels the main dimension loss in the growing prime sieve

The [dimension-uniform actual-prime sieve](./gilbreath_growing_depth_and_run_dimension_uniform_prime_sieve_20261214.md) inverts each newest gap without enumerating full comparison charts. Its per-tuple Selberg cost still grows rapidly with dimension. A **total** support-span bound, rather than a separate bound on each gap, supplies a factorial that cancels the main part of that cost.

Take \(J=\log\log X,\ k=d+r+1\le J\), \(X^\epsilon\le H\le X\), and use the same \(r\)-output bank \(\mathcal F_B\subseteq[0,B]^r\) as in that theorem. Count starts whose \(k\) consecutive supporting primes lie in the interval and whose **total half-gap span is at most \(B=\lceil L\log X\rceil\)**, with \(1\le L\le\log X\). The retained count has upper bound
\[
 \frac{H}{\log X}\,
 \exp\!\left(C_\epsilon k\log\log(3J)+(r+2)\log k+(\log2)dr\right)
 \frac{L^d|\mathcal F_B|}{(\log X)^r}
 \;+\;H^{1/2+o(1)} .
\]
Removing the total-span restriction costs \(O(kH/B)\) as before. The new term is \(k\log\log J+(r+2)\log k\) rather than \(k\log J\); the separate boundary-inversion term \(dr\log2\) is unchanged.

## Exact simplex count of initial shapes

Let \(u\) be the minimum of the **first \(d\)** top half-gaps, not the first gap alone. Subtract it from every gap. On these \(d\) initial coordinates the residuals are nonnegative, one is zero, and their sum is at most \(B\). There are at most \(d\binom{B+d-1}{d-1}\) possible initial shape vectors, by choosing an index attaining the minimum and bounding all other residuals in the integer simplex. Also \(u\le B/d\). The later residuals can be negative; this does not matter because the outputs are translation-invariant and the newest-gap inversions apply on signed inputs. Each of the \(r\) chosen output heights costs at most \(2^d\) scalar inverse branches. The total shape and translation count is consequently at most
\[
 B\binom{B+d-1}{d-1}2^{dr}|\mathcal F_B|
 \ll \frac{B^d}{(d-1)!}\,2^{dr}|\mathcal F_B|,
\]
since \(d^2/B=o(1)\) in this range. For the discarded windows sum their total spans over all starts: every individual prime gap occurs in at most \(k-1\) windows.

## Match the factorial against the Selberg denominator

Use the same sieve, cutoff \(z=H^{1/(4C_0k)}\), and discriminant \(\Delta\) as in the linked dimension-uniform proof. The good-prime logarithmic product costs \(k\log k+O_\epsilon(k\log\log(3J))\) relative to \(kJ\), not a bigger dimension-dependent term. Indeed \(\log\log z=J-\log k+O_\epsilon(1)\); start the product at \(2k\), costing \(O(k\log\log(3k))\). For \(\Delta\), \(\log\Delta=O(k^2J)\). Split its prime divisors at \(Ck^2J\): the high part contributes \(O(k)\) to the log-product loss, while the low part, summed over **primes** rather than all integers by Mertens, contributes \(O(k\log\log(3J))\). The same denominator truncation and Selberg remainder bounds apply, so
\[
 G\ge(\log X)^k\,k^{-k}\exp[-C_\epsilon k\log\log(3J)] .
\]
The simplex cancels almost all of \(k^k\): \(k^k/(d-1)!\le e^{O(k)}k^{r+2}\), by the elementary factorial inequality, also when \(d=1\). Multiplying gives the bound. The remainder is the same as before because fewer top tuples are counted.

## Two ranges where the improvement is visible

- A **single literal zero on a short-span cone**: take \(L=1\), \(r=1\), \(|\mathcal F_B|=1\). Its count is \(o(H/\log X)\) for \(d\le c_\epsilon J/\log\log(3J)\), with a small fixed \(c_\epsilon>0\). This improves the short-span range \(J/\log J\). It does *not* say such short cones are typical at this depth, or discard the span condition.
- **Unrestricted span with a growing block**: fix \(\eta,\delta>0\); each test asks for zero or a positive multiple of at least \((\log X)^\eta\). Set \(\eta_0=\min(1,\eta)\). For \(r\ge(1+\delta)\log J/\eta_0\) and \(k\le J\), take \(L=J^{1+\delta/2}\). Then \(k/L=o(1)\). The bank denominator is at least \(e^{\eta_0 rJ}\). Beyond the factor \(L^{d+r_1}\), the new sieve and inversion penalties are \(o(rJ)\) in this range, so the retained count is also \(o(H/\log X)\). This allows depth up to the full stated \(k\le J\) ceiling once the block is long enough, rather than a small multiple of \(J\) in the earlier convenient consequence.

The comparison-bank atlas gives the \(2^d\) inverse count, and the output-dimension card lets the same estimate use any permitted vector bank. The separate span-fiber card is the useful organizing difference: a sum budget is a simplex, not a cube. These savings do not count parity or a fixed small modulus on a growing collar and do not bound the longest run at the prime wall.
