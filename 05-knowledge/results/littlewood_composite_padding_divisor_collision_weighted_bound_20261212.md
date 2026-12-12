# A sharper lower bound for composite heat padding

In the [single repeated odd padding model](https://github.com/eliottcassidy2000/math/blob/b8c3cdbd73bb113556f34fe6cb66d55d4127aca1/05-knowledge/results/heraclitus_equal_moment_heat_camouflage_odd_padding_rank_20261212.md), let \(G_R\) be the least odd padding size admitting distinct residual signatures whose padded frequency-lattice readings agree and whose ordinary moments \(0,1,\ldots,R\) match. Then
\[
\boxed{\quad
\log G_R\ge \big(1/\log 5-o(1)\big)\log R\,\log\log R .
\quad}
\]
This improves the \(1/(3\log 2)\) lower constant of the [prime-padding and divisor-growth note](https://github.com/eliottcassidy2000/math/blob/59752c48745b4a0b9e1ea8c8ea44a17beaa35b62/research/prime-padding-heat-moment-rank-and-divisor-growth.md). The \(1/\log 2\) upper constant from using invisible divisor slots and the prime-padding lower constant are unchanged. All logarithms are natural. The gain comes from factoring out the shared part of a collision pair **and** charging the divisor count at the reduced size before summing pairs.

## 1. Normalize each colliding pair

In a visible reduced conductor \(k\) a size slot \(gk\) has \(g\mid G\), \(\gcd(k,G/g)=1\), and phase given by \(G/g\) modulo sign. Only two types of slots can be used in a nonzero signed residual: invisible slots dividing \(G\), and visible slots in a class with at least two elements. For a pair of slots in the same visible class, put
\[
u=G/g,\qquad v=G/g',\qquad
u=da,\quad v=db,\quad d=\gcd(u,v).
\]
Then \(a,b\) are coprime, \(abd\mid G\), and \(a\ne b\). Because \(k\) is coprime to \(d\), the agreement \(u\equiv\pm v\bmod k\) implies that \(k\) divides \(a+b\) or \(|a-b|\), **not just** the unreduced \(u+v\) or \(|u-v|\).

There are at most \(\tau(|a-b|)+\tau(a+b)\) conductors for this pair, and each conductor supplies at most two covered slots. Counting a slot more than once is harmless. Thus the total number of potentially nonzero residual slots is at most
\[
\tau(G)+2\!\!\sum_{\substack{abd\mid G\\ (a,b)=1,\ a\ne b}}
 \big(\tau(|a-b|)+\tau(a+b)\big).
\]

## 2. Charge the divisor weight before taking the product over primes

Put \(L=\log G\), \(Y=L/(\log L)^3\), and \(\alpha=\log 2/\log Y\). Uniformly for \(1\le t\le2G\),
\[
\tau(t)\le \exp(o(L/\log L))\, t^\alpha.
\]
Indeed primes below \(Y\) contribute at most \(Y\cdot O(\log L)\) to \(\log\tau(t)\), while for primes at least \(Y\), the bound \(e+1\le2^e\) gives contribution at most \(\alpha\log t\). No asymptotic in \(t\) is required.

Because \((a+b)^\alpha\le2^\alpha(a^\alpha+b^\alpha)\), symmetry reduces the visible-slot estimate, up to subexponential factors in \(L/\log L\), to
\[
\sum_{\substack{abd\mid G\\(a,b)=1}} a^\alpha
   =\prod_{\ell^e\parallel G} F_e(\ell^\alpha).
\]
The local polynomial \(F_e(x)\) sums \(x^i\) over nonnegative triples \((i,j,t)\) with \(i+j+t\le e\) and \(\min(i,j)=0\). The variables mark the exponents in \(a,b,d\). If we drop the last constraint, expanding \((x+3)^e\) counts all remaining allocations to \(a,b,d\), or unused exponent, with positive multinomial multiplicity. Hence \(F_e(x)\le(x+3)^e\). We also have \(F_e(x)\le(e+1)^2x^e\) for \(x\ge1\): the triples satisfying the constraint number \((e+1)^2\), in bijection with the two choices of divisors' exponents before removing their minimum.

For each \(\ell\ge Y\), \(\ell^\alpha\ge2\). Since \(t\mapsto\log(3+\exp(\alpha t))/t\) is decreasing for \(t>0\) (its derivative numerator is less than \(\alpha t-\log(3+\exp(\alpha t))<0\)), we obtain
\[
\sum_{\ell\ge Y} e\log F_1(\ell^\alpha)
 \le \frac{\log 5}{\log Y}\sum_{\ell\ge Y}e\log\ell .
\]
For \(\ell<Y\), use the second estimate: the \((e+1)^2\) factors have aggregate logarithm at most \(O(Y\log L)=o(L/\log L)\); the remaining logarithm is at most \((\log 2/\log Y)\sum_{\ell<Y} e\log\ell\). Combining both estimates bounds the visible-slot sum by
\[
\exp\big((\log 5+o(1))L/\log L\big).
\]
Invisible slots obey the smaller divisor bound.

## 3. Moment obstruction and scope

A nonzero signed measure supported on at most \(R+1\) distinct sizes cannot have moments \(0,\ldots,R\) all vanish: a square Vandermonde system on its support is invertible. Thus at least \(R+2\) potentially nonzero slots are necessary. Inverting the preceding growth bound yields the theorem. The proof neither assumes a maximal-rank moment matrix for composite padding nor constructs a matching-size example; the remaining gap to \(1/\log 2\) is genuine here.
