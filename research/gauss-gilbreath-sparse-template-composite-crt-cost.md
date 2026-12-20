# A shorter CRT certificate for consecutive-prime templates

[The recurrent five-unit result](https://github.com/eliottcassidy2000/abstract-structures/blob/81f0ad3f94c4398e2993f5d6df2f99abe832100c/abstract-concepts/gilbreath-five-unit-no-small-prime-wheel-exception.md) separates wheel admissibility from adjacency. Its conditional adjacency proof assigns a fresh large prime to every unmarked integer. The same step can be made substantially cheaper for the sparse marked words arising in the Gilbreath ledger.

Let \(A\subseteq[0,S]\cap\mathbb Z\) be an admissible collection of \(k\ge1\) marked offsets, \(S\ge3\), including the two endpoints when testing a prime-gap word. There is a squarefree modulus \(M\) and a start class \(x_0\bmod M\) such that:

1. no prime dividing \(M\) divides any \(x_0+a\), \(a\in A\);
2. every unmarked \(u\in[0,S]\) has \(x_0+u\) divisible by at least one prime of \(M\);
3. \(\log M=O\!\left(S\log(2+k\log S)\right)\), with an absolute implied constant.

In particular for \(k=O(\log S)\), the log modulus is \(O(S\log\log S)\) rather than \(O(S\log S)\) for one large prime per unmarked slot. This concerns the cost of the composite-blocking certificate. Obtaining primes at the marked offsets on its progression still uses Dickson, and no unconditional attainment of a Gilbreath ceiling is implied.

## Reuse the old wheel before buying a new prime

Put \(y=\max(3,k\log S)\), and first suppose \(y<S\). At each prime \(p\in(y,S]\) choose independently and uniformly a forbidden offset class among those containing no mark of A. Such a class exists by the all-wheel admissibility hypothesis. The imposed congruence is \(x_0\) equal to the negative of this class modulo p. For an unmarked \(u\), if its class contains no mark then its chance of being covered at p is at least \(1/p\). A prime where this opportunity is unavailable must divide one of the nonzero differences \(u-a\), whose absolute values are at most S. Therefore
\[
  \sum_{\substack{y<p\le S\\p\mid\prod_{a\in A}(u-a)}}\frac1p
  \ \le\ \frac{k\log S}{y\log y}\ \le 1.
\]
Indeed the product has at most \(k\log S/\log y\) distinct factors above y. By Mertens' prime harmonic estimate ([notes](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf)) the survival probability of u is
\[
 \le \exp\left(-\sum_{y<p\le S}1/p+1\right)
 \ll \frac{\log y}{\log S}.
\]
This argument is uniform in the marked shape: no equidistribution of its gaps is assumed. Thus some assignment leaves at most \(O(S\log y/\log S)\) still-uncovered positions. It can also be chosen deterministically by preserving or decreasing the conditional expected survivor count at each prime. The product of the first-stage primes has log \(O(S)\) by Chebyshev's bound.

Give each still-uncovered offset its own new prime larger than S. By the prime number theorem, or the standard two-sided Chebyshev bounds with a sufficiently large constant, there are more than \(S+1\) primes between \(S\) and \(C S\log S\) for sufficiently large S. Each new prime therefore has log \(O(\log S)\) and cannot hit a mark, because all differences have magnitude at most S. This stage has log cost \(O(S\log y)\). If \(y\ge S\), skip the first stage and use the trivial certificate, which already satisfies the claimed bound. The finitely many small S can be covered by adjusting the absolute constant. CRT combines the first-stage and fresh-prime assignments.

Finally, on \(x=x_0+Mn\) the marked forms remain admissible: at a divisor of \(M\) none vanishes, and at any other prime the parameter change is invertible. For large positive n all unmarked values are proper multiples of their assigned primes. This is why the certificate supports the conditional consecutive-prime use, not merely a prime tuple with intervening primes.

The [literal internal-mark wheel](https://github.com/eliottcassidy2000/math/blob/df59a6d2442d770785dd8433c52c7cfec0dfe33f/research/euclid-gilbreath-literal-repeat-wheel-runs.md) normally uses forbidden classes to rule out a whole word. Here the surviving unused classes are the resource: choose those that remove many intervening offsets without changing any of the named marked primes. The [five-unit all-wheel templates](https://github.com/eliottcassidy2000/math/blob/1f9bc3e39983cf85dc84a043410a274371cc0f71/research/euler-gilbreath-five-unit-all-wheel-eleven-collars.md) fit the sparse case, since the recurrent maximal words have logarithmically many marks in their span.
