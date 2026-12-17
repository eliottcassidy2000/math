# Sharp order for two-band guards on the high-modulus five-gram hull

On the shortest fixed [five-gram placement](https://github.com/eliottcassidy2000/abstract-structures/blob/90078eca8ce4fea51d364dbfc26a3054ccae2bd9/research/gilbreath-high-modulus-disjoint-hull-guard-frontier.md) of span \(H=4M+1242\), fix \(0<\theta<1/2\). Allow guards either at primes at most \(M^\theta\), or at primes greater than \(H\); no primes in between. The sharp *order* of the guard count is
\[
 \Theta_\theta(M/\log M).
\]
In fact the number of primes above the hull is at least
\[
 (4e^{-\gamma}\theta^{-1}f(1/\theta)+o(1))\,M/\log M,
\]
where \(f\) is the dimension-one lower sieve function. In the range \(1/3\le\theta<1/2\), the coefficient is \(8\log(1/\theta-1)\). This is a lower bound on guard certificates, not a test ruling out genuine consecutive-prime windows.

## Proof

Use just the interiors of the two gaps of length \(2M+4\). Both are disjoint full intervals of unwanted offsets; together they have \(X=4M+6\) sites. Assign a residue even at any unused prime up to \(z=M^\theta\). Enlarging the small-guard set only decreases the remaining count. By CRT we can translate the two intervals so that every named small-prime condition is now divisibility by its prime. For each squarefree \(d\) supported on the small primes, the count of translates divisible by \(d\) is \(X/d+O(2)\), uniformly in the phases and in the location of the intervals. This is the dimension-one sieve with one removed residue per prime.

Use [Iwaniec's Rosser sieve](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=) at level \(D=X/(\log X)^3\). The total remainder over \(d\le D\) is \(O(D)=o(X/\log X)\). Since \(\log D/\log z\to1/\theta>2\), the lower sieve and Mertens' product give at least \((f(1/\theta)+o(1))X e^{-\gamma}/\log z\) surviving sites, with a positive coefficient. Each prime greater than the hull can guard at most one site. The upper bound is the [many-site guard construction](https://github.com/eliottcassidy2000/math/blob/afb6d96b4763c85548663493cf013730dc552816/research/gilbreath-high-modulus-small-guards-sublinear.md), choosing \(Y=\lfloor M^\theta\rfloor\) in its independent legal-residue stage and using distinct primes above the hull only for the leftovers. The same proof of its expectation gives \(O_\theta(M/\log M)\), while using all small primes costs \(o(M/\log M)\).

## What intermediate primes would have to buy

For unrestricted guards, the same lower sieve gives a necessary weighted inequality. Write \(B\) for the chosen primes in \((M^\theta,H]\) and \(L\) for the number chosen above \(H\). Then
\[
 L+\sum_{p\in B}\left(\frac{4M+6}{p}+2\right)
 \ \ge\
 (4e^{-\gamma}\theta^{-1}f(1/\theta)+o(1))M/\log M .
\]
A prime covers at most its one residue class in each interval, giving the indicated capacity; overlaps can only make the coverage smaller. In particular, a scheme using \(o(M/\log M)\) singleton guards must use at least \(\Omega_\theta(M^\theta/\log M)\) intermediate primes. This identifies where any improvement over the small-guard-plus-singleton construction has to come from, without concluding that arbitrary intermediate primes can achieve it.
