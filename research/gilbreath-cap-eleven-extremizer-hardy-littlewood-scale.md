# The cap-eleven record: large height exclusions are still far below its heuristic scale

The [unique cap-eleven maximizer up to reversal](https://github.com/eliottcassidy2000/math/commit/4f4f0a8eff6936e486f48198e51627c80a5fa5aa) is a 141-site tape of span 1826. Its Hardy–Littlewood singular series has natural logarithm about **223.05**. Even with that enormous factor, the main-term count for one orientation is still tiny at the checked finite heights: \( \mathfrak S X/(\log X)^{141}=1\) on its large-\(X\) branch only around \(X=10^{304.36}\). This is a count-one scale in the [prime tuple conjecture](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/jlms.12663), not a prediction with a proved error of where the first run occurs.

## Computation and tail

Take the doubled cumulative offsets \(A\) of the certified word. If \(\nu_p=|A\bmod p|\), then
\[
 \log\mathfrak S=\sum_p \left[\log(1-\nu_p/p)-141\log(1-1/p)\right].
\]
For \(p>1826\) all selected offsets are distinct mod \(p\), so the tail uses only \(\nu_p=141\). The sum through \(Y=2{,}000{,}000\) is approximately 223.0478111453. The omitted tail is nonpositive, and its absolute value is at most
\[
 \frac{141^2}{2(1-141/Y)}\sum_{n>Y}\frac1{n^2}\le
 \frac{141^2}{2(1-141/Y)Y}<0.005 .
\]
This bounds the analytic truncation error; the quoted finite sum was evaluated in floating point. Reversal has the identical \(\nu_p\) profile and hence the identical singular series. At \(X=6.15\cdot10^{39}\), the model main term for one orientation is of order \(10^{-140}\), so the exact finite CRT exclusions do not put the conjecture under stress.

## How important is the adjacency fence at that nominal scale?

Of the 773 unmarked odd sites at an odd start, 651 are already excluded from being prime by the forced small wheel; the other 122 are individually admissible extensions. For an extra set \(B\) of \(t\) distinct offsets among these 122, write \(d_p=|(A\cup B)\bmod p|-|A\bmod p|\). Its singular-series ratio is
\[
 C_B=\frac{\mathfrak S(A\cup B)}{\mathfrak S(A)}
     =\prod_p \frac{1-d_p/(p-\nu_p)}{(1-1/p)^t}.
\]
A zero factor means the extensions cannot all be prime, for starts above that prime. Beyond the span the ratio factor only depends on \(k=141,t\) and \(p\). For \(t=1,2\), the absolute log-tail beyond \(Y\) is at most \((tk+t^2)/(Y(1-(k+t)/Y)^2)\), by expanding the two logarithms and bounding with the all-integer reciprocal-square tail.

Over the 122 individual extensions the ratios sum to \(680.208\) approximately; over unordered pairs they sum to \(228785.029\) approximately. There are precisely 12 pairwise zero cases: mod 61 there are two permitted start phases, 40 and 59. Three unmarked offsets \((326,570,936)\) kill phase 40 if added; four \((2,978,1466,1710)\) kill phase 59. Pairs across these two sets kill both phases. No other prime has its two or fewer remaining phases exhausted by such an unmarked pair. These are actual deterministic constraints among possible extra prime sites, not a claim of independent Bernoulli gaps.

Under the prime tuple conjecture for these fixed sets, conditional on all selected sites being prime at a uniformly chosen start up to \(X\), the expected extra count is asymptotic to \(680.208/\log X\), and the mean of the unordered pair count to \(228785.029/(\log X)^2\). Evaluating these leading terms at the nominal count-one scale gives about 0.97 and 0.47. So adjacency is a further finite correction worth retaining, but not the source of the \(10^{304}\) order. These asymptotics are conditional and the finite-\(X\) evaluations are heuristic.

## Reproduction

Take the offsets from the [certified word](https://github.com/eliottcassidy2000/math/commit/f095e75cbd20aa0a7d7dceff694e7e6cdf97e7d8). Sieve the primes through \(Y\); for each one through 1826 store the set of marked residues. For larger primes accumulate the common tail using \(k\) and \(t\), rather than building new sets. Sum log factors and exponentiate each of the extension ratios only after checking for a zero. The atlas links are [private-owner transport](https://github.com/eliottcassidy2000/math/commit/ed019a27bf7a6ab722d3e876eab4c928a7f2eb7e) for the two mod-61 private phases, [weighted endpoint costs](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) for separating the main rarity from a conditional correction, and [joint shadow surplus](https://github.com/eliottcassidy2000/math/commit/23701cc2fe947ab11f8b168e3f2cea5a05d07edb) for keeping two named extra addresses rather than multiplying marginal counts.
