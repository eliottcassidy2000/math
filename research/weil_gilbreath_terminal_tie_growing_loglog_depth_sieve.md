# A growing-depth upper bound for early terminal ties on actual consecutive primes

The [fixed-depth terminal-tie estimate](https://github.com/eliottcassidy2000/math/blob/f48cb6e616734b1d9d35bf60fe67188948442957/research/weil_gilbreath_terminal_tie_depth_diverges_in_density.md) leaves the number of folds fixed before the prime scale grows. An elementary truncated sieve makes the number grow. Let \(\ell=\log\log X\). For every fixed \(c<1/3\), almost all prime endpoints in \([X,2X]\) have **no exact terminal tie in the first \(\lfloor c\ell/\log\ell\rfloor\) folds of the gap row**. This is an exclusion of early ties, not an existence assertion for later ties.

More precisely, take fixed \(A>1\), \(c>0\) with \(c(A+2)<1\), and \(1\le D\le c\ell/\log\ell\). The fraction with a tie at depth \(1\le d\le D\) is at most
\[
 O_{A,c}\left(D\,\ell^{-A}\right)+
 \exp\!\left(-[1-c(A+2)-o(1)]\,\ell\right).
\]
Using \(A>2\) gives a growing-depth version of the [real sign-fiber dimension bound](https://github.com/eliottcassidy2000/math/blob/e92c3af3b7bda66760336e48d2dc51b4c6ec6af6/research/weil_gilbreath_fixed_depth_signs_leave_density_one_dimension.md): for any fixed \(c<1/4\) the entire first \(D\) folds of supplied signs still leave relative real dimension \(1-o(1)\) per movable prime label in the interval. This is not a claim about finding a second integer or prime-labelled tape.

## Count short hulls with one tie

Use the total-length cutoff \(H=(\log X)\ell^A\). The sum of the lengths of the last \(D+1\) gaps, over endpoints in \([X,2X]\), is at most \(2X(D+1)\): any one gap appears in at most \(D+1\) such hulls. Discard the endpoints whose hull length exceeds \(H\). Their proportion is \(O(D\ell^{-A})\) by the prime number theorem. On the remaining endpoints the \(d+2\) sites supporting a depth-\(d\) tie lie within span \(H\).

Given the first \(d\) gaps in that hull, the last gap propagates by \(d\) maps \(x\mapsto|x-b_i|\), with fixed drivers \(b_i\). Each map has at most two preimages of a value. Thus there are at most \(2^d\) last gaps giving a zero at that row, without requiring it to be the first zero. The first \(d\) positive gaps sum to at most \(H\), so the number of relative offset tuples is at most
\[
 2^d\binom{\lfloor H\rfloor}{d}\le (2eH/d)^d.
\]
The factorial here matters when \(d\) grows.

## A uniform elementary upper-bound sieve

Write \(k=d+2\) and fix one tuple of \(k\) distinct offsets of span \(\le H\), anchored at the smallest site. For every sieving prime \(q>H\) there are exactly \(k\) forbidden classes. Ignore all primes \(q\le H\), and sieve only \(H<q\le z\), where \(J\) is the smallest even integer \(\ge100k\ell\) and \(z=X^{1/(4J)}\). For all sufficiently large \(X\), \(H<z<X/2\), and every prime in a tuple under consideration is \(>z\). Truncate inclusion-exclusion from above at order \(J\). Every squarefree modulus \(b\) in this truncation is at most \(z^J=X^{1/4}\). Chinese remaindering gives its number of bad classes as \(\rho(b)=k^{\omega(b)}\le b\). The cumulative error from counting residue classes in an interval of length at most \(2X\) is therefore \(O(\sum_{b\le X^{1/4}}b)=O(X^{1/2})\), with absolute constants.

In the density part, put \(\mu=\sum_{H<q\le z}k/q\le 2k\ell\) for large \(X\). Bonferroni for independent events of probabilities \(k/q\) shows the truncated upper sum exceeds the full product by at most \(\mu^{J+1}/(J+1)!\), which is \(\le e^{-200k\ell}\). By the [reciprocal-prime estimate of Mertens](https://math.colgate.edu/~integers/graham17/graham17.pdf),
\[
 \prod_{H<q\le z}(1-k/q)
 \le \exp\!\left(-k\sum_{H<q\le z}1/q\right)
 \le (C\log H/\log z)^k
 \le \left(C'k\ell^2/\log X\right)^k .
\]
Thus the number of placements of any fixed tuple is at most \(O(X(C'k\ell^2/\log X)^k+X^{1/2})\), uniformly in the growing \(k\). No conjectural prime correlation, and no fixed-\(k\) sieve error term, is needed. The number of tuples across depths is \(X^{o(1)}\), so the accumulated \(X^{1/2}\) errors are negligible.

For a given depth divide the main bound times \((2eH/d)^d\) by \(\asymp X/\log X\) endpoints. Use \(k=d+2\) and \(((d+2)/d)^d\le e^2\): this is at most a polynomial in \(\ell\) times
\[
 \exp\big(-\ell+d(A+2)\log\ell+O(d)\big).
\]
Sum over depths and include the discarded endpoints. For the rank statement charge at most \(D\) tie equations to any discarded endpoint and sum the sieve estimate for every depth at the others. Relative rank loss is at most \(O(D^2\ell^{-A})+\exp(-[1-c(A+2)-o(1)]\ell)\); fixing signs makes all remaining inequalities strict in a neighborhood of the reference. This proves both claims.

**Scope.** The [fixed-modulus decoder](https://github.com/eliottcassidy2000/math/blob/2c8d2ea1450911de58df3776c2e3b456a21fcced/research/gilbreath-fixed-modulus-first-tie-count-sparse-periodic-jumps.md) counts alternative starts once the tie and drivers are supplied. The [variable-modulus hardness carrier](https://github.com/eliottcassidy2000/abstract-structures/blob/d5d4317cae470bd19c333b6e6f6927a67d6bd64a/abstract-concepts/terminal-tie-residue-filter-subset-sum.md) addresses a different input. Here the unknown latest gap costs at most \(2^d\) *conditional* on earlier gaps; actual primality pays for compatible placements. Neither decoder nor this sieve predicts a tie, excludes modular runs, proves a Cramér-scale gap bound, or settles the wall.
