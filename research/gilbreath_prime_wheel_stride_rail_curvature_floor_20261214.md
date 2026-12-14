# Every stride rail of the actual prime tape pays a curvature bill

The [top-gap wheel mismatch lemma](https://github.com/eliottcassidy2000/math/blob/ef03868fe743190a1bef092d6906d355269f5065/research/gilbreath_actual_gap_wheel_period_obstruction_and_quadratic_barrier_20261214.md) counts disagreements of gaps at a shift \(P\). There is also a larger, **rail-by-rail** lower bound for a different observable: the second stride difference of the prime **labels**. These rails are sampled from the actual tape. The proof needs neither an upper bound on a single gap nor a zero-location hypothesis.

Let \(p_0<\cdots<p_{N-1}\) be a consecutive odd-prime block of span \(T=p_{N-1}-p_0\), and \(1\le P\le N/4\). Choose an odd primorial \(Q\) through wheel cutoff \(B\), with \(Q\ge4PT/N\). For a marked phase \(0\le a<P\), follow \(p_a,p_{a+P},\ldots\); let \(n_a=\lfloor(N-1-a)/P\rfloor\) be the number of strides on it and \(S_a=(p_{a+n_aP}-p_a)/2\). Count \(E_a\) instances where the second stride difference, divided by two, is not zero modulo \(Q\). Then the exact inequality is
\[
 n_a\le 2B(E_a+1)+ S_a/Q .
\]
Consequently if \(B\) is the least cutoff meeting the displayed wheel criterion and \(N/P\) is larger than a sufficient constant times \(B\), every rail, not merely the tape average, has
\[
 E_a\gg {N\over P\log(2+PT/N)} .
\]
Summing all \(P\) rails yields \(\gg N/\log(2+PT/N)\) second-stride mismatches in this observable. This is different from the count of ordinary half-gap-shift disagreements; it is not a factor-\(P\) improvement for that other observable.

## Charge long straight rails to the actual span

On a single rail the positive half-increments are \(d_i=(p_{a+(i+1)P}-p_{a+iP})/2\). Split that list at its \(E_a\) residue mismatches, so each piece has one constant increment mod \(Q\). If a piece has at least \(2B\) increments, it contains enough prime labels for two full residue periods at any wheel prime \(\ell\le B\). Were the drift nonzero mod \(\ell\), it would contain at least two actual prime labels divisible by \(\ell\), impossible even if one is \(\ell\) itself. Thus the common increment on a long piece is zero modulo the entire wheel. Every positive increment there spends at least \(Q\). Long pieces account for at most \(S_a/Q\) sites, short pieces for at most \(2B(E_a+1)\), proving the inequality. If all labels exceed \(B\), the factor \(2B\) can be replaced conservatively by \(B\).

Now \(n_a\ge N/(2P)\) for \(P\le N/4\), and \(S_a/Q\le T/(2Q)\le N/(8P)\le n_a/4\) separately on every rail. The elementary prime log-sum bound used in the [prior wheel theorem](https://github.com/eliottcassidy2000/math/blob/ef03868fe743190a1bef092d6906d355269f5065/research/gilbreath_actual_gap_wheel_period_obstruction_and_quadratic_barrier_20261214.md) gives \(B=O(\log(2+PT/N))\) for the minimal wheel. This needs only the span of the block. It remains uniform when the period varies with the block.

Writing \(g_i=(p_{i+1}-p_i)/2\), the marked observable is
\[
 \frac{p_{i+2P}-2p_{i+P}+p_i}{2}
   =\sum_{j=0}^{P-1}(g_{i+j+P}-g_{i+j}).
\]
Thus one ordinary shifted-gap mismatch can affect at most \(P\) rail centers. A single isolated nonzero in that shifted-gap word really affects \(P\) centers of the sum away from boundaries. This is why discarding the rails does not preserve the stronger count.

## Actual prime replay and the quadratic barrier

On the first 65,536 odd primes the span is 821,644. Exact data:

| stride | wheel | total rail mismatches | smallest rail count | smallest guaranteed count |
|---:|---:|---:|---:|---:|
| 1 | 105 | 62,993 | 62,993 | 4,401 |
| 16 | 1,155 | 64,809 | 4,038 | 169 |
| 64 | 15,015 | 65,036 | 1,008 | 38 |
| 256 | 15,015 | 64,757 | 249 | 8 |
| 1,024 | 255,255 | 63,365 | 60 | 1 |

Replay by sieving primes through 1,000,000, taking the first 65,536 odd primes, and counting the displayed three-label numerator over all eligible \(i\). Per rail the certified lower integer count is \(\max(0,\lceil(n_a-S_a/Q)/(2B)\rceil-1)\). The wheel is the least odd primorial above the stated threshold.

The linear rail argument does not force the **third** stride difference to be nonzero. The quadratic progression of offsets \(j(j+1)\) already omits a residue at every odd prime for every fixed length, and is constant-zero in its third difference. The [joint quadratic launch sieve](https://github.com/eliottcassidy2000/math/blob/344b5ceb069b5d6453ccd1a354a036b0effb3dcd/research/gilbreath_many_shift_quadratic_packet_sieve_and_elliptic_trace_20261214.md) can control launches of a fixed shape, not turn this admissible template into an all-depth wall veto. This transfer retains the distinct phase addresses as in [mixed-color prime rails](https://github.com/eliottcassidy2000/abstract-structures/blob/b10c972d2c2095d70c024543ada315c7945d99c0/abstract-concepts/gilbreath-mixed-color-residue-rails-sparse-sign-cofactor.md), but observes integer prime labels modulo a growing full wheel, not a single parity color or the height-three plateau.
