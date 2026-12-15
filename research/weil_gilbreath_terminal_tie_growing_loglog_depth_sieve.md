# A growing-depth upper bound for early terminal ties on actual consecutive primes

The [fixed-depth terminal-tie estimate](https://github.com/eliottcassidy2000/math/blob/f48cb6e616734b1d9d35bf60fe67188948442957/research/weil_gilbreath_terminal_tie_depth_diverges_in_density.md) leaves the number of folds fixed before the prime scale grows. An elementary truncated sieve makes the number grow. Let \(\ell=\log\log X\). For every fixed \(c<1/2\), almost all prime endpoints in \([X,2X]\) have **no exact terminal tie in the first \(\lfloor c\ell/\log\ell\rfloor\) folds of the gap row**. This is an exclusion of early ties, not an existence assertion for later ties.

More precisely, take fixed \(A>1\), \(c>0\) with \(c(A+1)<1\), and \(1\le D\le c\ell/\log\ell\). The fraction with a tie at depth \(1\le d\le D\) is at most
\[
 O_{A,c}\left(D\,\ell^{-A}\right)+
 \exp\!\left(-[1-c(A+1)-o(1)]\,\ell\right).
\]
Using \(A>2\) gives a growing-depth version of the [real sign-fiber dimension bound](https://github.com/eliottcassidy2000/math/blob/e92c3af3b7bda66760336e48d2dc51b4c6ec6af6/research/weil_gilbreath_fixed_depth_signs_leave_density_one_dimension.md): for any fixed \(c<1/3\) the entire first \(D\) folds of supplied signs still leave relative real dimension \(1-o(1)\) per movable prime label in the interval. This is not a claim about finding a second integer or prime-labelled tape.

## Count short hulls with one tie

Use the total-length cutoff \(H=(\log X)\ell^A\). The sum of the lengths of the last \(D+1\) gaps, over endpoints in \([X,2X]\), is at most \(2X(D+1)\): any one gap appears in at most \(D+1\) such hulls. Discard the endpoints whose hull length exceeds \(H\). Their proportion is \(O(D\ell^{-A})\) by the prime number theorem. On the remaining endpoints the \(d+2\) sites supporting a depth-\(d\) tie lie within span \(H\).

Given the first \(d\) gaps in that hull, the last gap propagates by \(d\) maps \(x\mapsto|x-b_i|\), with fixed drivers \(b_i\). Each map has at most two preimages of a value. Thus there are at most \(2^d\) last gaps giving a zero at that row, without requiring it to be the first zero. The first \(d\) positive gaps sum to at most \(H\), so the number of relative offset tuples is at most
\[
 2^d\binom{\lfloor H\rfloor}{d}\le (2eH/d)^d.
\]
The factorial here matters when \(d\) grows.

## A uniform elementary upper-bound sieve

Write \(k=d+2\) and fix one tuple of \(k\) distinct offsets of span \(\le H\), anchored at the smallest site. Let \(\Delta\) be the positive product of all pairwise differences. At all primes \(q\nmid\Delta\) there are exactly \(k\) forbidden classes. Sieve only \(Y<q\le z\) with \(q\nmid\Delta\), where
\[
 Y=\max(2k,\log(3\Delta)),\qquad
 z=X^{1/(4J)},\qquad
 J=\text{the smallest even integer at least }100k\ell .
\]
For all sufficiently large \(X\), \(Y<z<X/2\), and every prime in a tuple under consideration is \(>z\). Truncate inclusion-exclusion from above at order \(J\). Every squarefree modulus \(b\) in this truncation is at most \(z^J=X^{1/4}\). Chinese remaindering gives its number of bad classes as \(\rho(b)=k^{\omega(b)}\le b\). The cumulative error in counting those classes in an interval of length at most \(2X\) is \(O(\sum_{b\le X^{1/4}}b)=O(X^{1/2})\), with absolute constants.

In the density part put \(\mu=\sum_{\mathrm{sieved}\ q}k/q\le2k\ell\). Bonferroni for independent events of probabilities \(k/q\) bounds the difference from the full product by \(\mu^{J+1}/(J+1)!\le e^{-200k\ell}\). There is no need to discard *all* primes below the span of the tuple: above \(Y\), the omitted divisors of \(\Delta\) cost at most \(\log\Delta/(Y\log Y)\le1/\log Y\) in the reciprocal-prime sum. Since \(\log\Delta\le\binom{k}{2}\log H\), we have \(\log Y=O(\log\ell)\). The [reciprocal-prime estimate of Mertens](https://math.colgate.edu/~integers/graham17/graham17.pdf) gives
\[
 \prod_{\mathrm{sieved}\ q}(1-k/q)
 \le \big(C\log Y/\log z\big)^k
 \le \left(C'k\ell\log\ell/\log X\right)^k .
\]
The number of placements is therefore \(O(X(C'k\ell\log\ell/\log X)^k+X^{1/2})\) uniformly in the growing \(k\). The number of tuples across depths is \(X^{o(1)}\), so the accumulated \(X^{1/2}\) errors are negligible.

For a given depth divide the main bound times \((2eH/d)^d\) by \(\asymp X/\log X\) endpoints. Using \(k=d+2\) and \(((d+2)/d)^d\le e^2\), this is bounded by a polynomial in \(\ell\) times
\[
 \exp\big(-\ell+d(A+1)\log\ell+d\log\log\ell+O(d)\big).
\]
Sum over depths and include the discarded endpoints. For the rank statement charge at most \(D\) tie equations to every discarded endpoint and sum the sieve estimate separately over depths at the remaining endpoints. Relative equality rank is at most \(O(D^2\ell^{-A})+\exp(-[1-c(A+1)-o(1)]\ell)\). Fixing signs makes the other inequalities strict at the reference, so the affine dimension bound follows.

## Sparse targets and large moduli

The proof also handles preassigned target sets \(T_d(X)\) of integer heights (they may depend on depth and scale but not the particular prime endpoint). Suppose \(\max_{d\le D}|T_d(X)\cap[0,H]|\le e^{(\theta+o(1))\ell}\) with fixed \(0\le\theta<1\). The last-gap count picks up this factor, giving the same bound with \(1-c(A+1)\) replaced by \(1-\theta-c(A+1)\). In particular, for \(0<\theta<1\), any one preassigned modulus \(q(X)\ge(\log X)^{1-\theta}\) has at most \(1+H/q(X)=e^{(\theta+o(1))\ell}\) multiples in the relevant height range. For \(c<(1-\theta)/2\), almost all endpoints avoid even a single hit of zero mod that modulus in these \(D\) rows (the assertion holds for odd prime moduli as well). This does not cover a modulus chosen after seeing an endpoint or fixed small moduli. The same statement at folded half-gap normalization follows by using the half-gaps as the variable gap labels and scaling their offsets by two.

**Scope.** The [fixed-modulus decoder](https://github.com/eliottcassidy2000/math/blob/2c8d2ea1450911de58df3776c2e3b456a21fcced/research/gilbreath-fixed-modulus-first-tie-count-sparse-periodic-jumps.md) counts alternative starts once the tie and drivers are supplied. The [variable-modulus hardness carrier](https://github.com/eliottcassidy2000/abstract-structures/blob/d5d4317cae470bd19c333b6e6f6927a67d6bd64a/abstract-concepts/terminal-tie-residue-filter-subset-sum.md) addresses a different input. Here the unknown latest gap costs at most \(2^d\) *conditional* on earlier gaps; actual primality pays for compatible placements. Neither decoder nor this sieve predicts a tie, excludes modular runs, proves a Cramér-scale gap bound, or settles the wall.
