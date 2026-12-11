# Full eleven-mark wheel coverage: the Jacobsthal lower bound and a greedy upper bound

Let \(d\) be a multiple of \(2310\), and require the eleven marks \(n+jd\), \(0\le j\le10\), to survive a prime wheel, with **every other integer** in \([n,n+10d]\) removed by that same wheel. Write \(B_{\rm full}(d)\) for the least possible largest prime in such a wheel, taking the wheel to include all primes up to that cutoff. Then
\[
 \sqrt d\,\log d\,\log\log d\ll B_{\rm full}(d)\ll d
 \qquad(d\to\infty,\;2310\mid d).
\]
The earlier [compressed cutoffs](https://github.com/eliottcassidy2000/math/commit/3887fb2fea1ab071987ba463ef634c06ac29cfb7) cover the pointwise-protection core only. Here all original offsets are retained in the calculation.

## Upper bound: run the small-prime greedy choice on the original interval

Set \(X=10d\); the unmarked offsets have size at most \(X\). For each prime \(p\le X\) choose one residue \(x_p\) for offsets, excluding the residues of the marked offsets. The forbidden list has size at most 11, and for \(p\le 11\) it has size one because \(p\mid d\). In particular at every prime there is an allowed choice, even when \(p\mid d\) above 11. Choose an allowed residue with the most uncovered offsets. If \(U\) are uncovered before this prime, at most \(11\lceil X/p\rceil\) of them are in forbidden classes; so averaging over the allowed classes gives at least \((U-11\lceil X/p\rceil)/p\) removals, with a negative lower bound just vacuous. Thus the same ratio recurrence \(U'\le(1-1/p)U+O(X/p^2+1/p)\) works without skipping any primes.

Divide by the cumulative product \(\prod_{p\le z}(1-1/p)\). Mertens' product bound makes the sum of normalized errors \(O(X+\log^2 X)=O(X)\). After processing primes through \(X\), only \(O(X/\log X)\) uncovered offsets remain. Take distinct primes from \((X,AX]\) for a sufficiently large absolute constant \(A\); the prime number theorem supplies enough. Such a prime covers any nominated offset without touching another offset or a mark. For the remaining unused primes up to \(AX\), choose any allowed class. CRT simultaneously realizes every choice as \(n\equiv-x_p\bmod p\).

## Lower bound: a full chart has a true Jacobsthal gap

Let \(P(B)=\prod_{p\le B}p\). For any single CRT chart, surviving offsets \(h\) are exactly those for which \(n+h\) is coprime to \(P(B)\). The first \(d-1\) offsets of a fully covered chart are a consecutive interval with no such survivor. Hence \(d\le g(P(B))\), where \(g(N)\) is the smallest length that always guarantees a number coprime to \(N\).

The [quadratic bound with the iterated-log improvement](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/A-quadratic-bound-for-Jacobsthals-function-September-25-2026/paper.pdf) gives \(g(N)\ll \omega(N)^2/(\log\log(3\omega(N)))^2\). Inserting \(\omega(P(B))=\pi(B)\asymp B/\log B\) gives \(d\ll B^2/(\log B\,\log\log B)^2\), and rearranging yields the asserted lower bound. The [classical Iwaniec bound](https://doi.org/10.1515/dema-1978-0121) already supplies the weaker \(B_{\rm full}(d)\gg\sqrt d\).

One extra observation separates local and primality questions: for every fixed \(d\) in scope, any complete wheel chart from the upper construction leaves an admissible set of eleven linear forms \(P(B)\,k+n_0+jd\). At wheel primes they are never divisible; at primes outside the wheel there are at most eleven forbidden classes. Thus Dickson's conjecture for this one family would supply infinitely many actual progressions of eleven consecutive primes of difference \(d\). The wheel argument itself proves neither that prime-tuple assertion nor Erdős #141.
