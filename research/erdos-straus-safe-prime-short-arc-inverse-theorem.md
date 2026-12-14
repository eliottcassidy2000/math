# A short-arc inverse theorem for near-critical safe-prime divisor boxes

This extends the [one-short classification](https://github.com/eliottcassidy2000/each-problem/blob/22c38af8593b55a832c9cb7a0226f0e6a28e4ae1/erdos-242/safe-prime-critical-divisor-budget.md) from one missing copy to a linear-size range of deficits, and gives an exact certificate for each box in that range.

**Theorem.** Let \(m=2r+1\) be prime with \(r\) an odd prime. Let \(u_1,\ldots,u_k\in\mathbb F_m^\times\setminus\{1\}\) be the active prime-factor copies of a fixed divisor box, with multiplicity. Assume \(k=r-s\) and \(1\le s\le\lfloor r/3\rfloor\). The product set \(D=\prod_i\{1,u_i\}\) has no opposite pair exactly in the following two cases:

1. Every \(u_i\) is a square.
2. For some generator \(a\) of \(\mathbb F_m^\times\), write \(u_i=a^{e_i}\) with \(|e_i|\) the least absolute logarithm modulo \(2r\). Then \(\sum_i |e_i|\le r-1\).

In a failing box containing a nonsquare, some generator's inverse pair contains at least \(r-2s+1\) of the copies. Thus one can try the one majority direction (unique as an inverse class since \(r-2s+1>k/2\) in the stated range), rather than trying every generator. At deficit two the sole permitted exceptional direction is \(a^{\pm2}\), if there is any exception at all.

## Proof

The two conditions are sufficient: minus one is a nonsquare, and all subset sums of signed integer lifts of total absolute weight at most \(r-1\) are in an interval of width \(r-1\).

For necessity suppose a nonsquare occurs and \(D\cap(-D)=\varnothing\), so \(|D|\le r\). The only possible nontrivial stabilizer not containing \(-1\) has order \(r\) and is the squares. That would make \(D\) the whole group, since \(D\) contains 1 and a nonsquare. Hence \(D\) is aperiodic, and so is every partial product in any ordering and grouping, because its stabilizer is inherited by the final product. [Kneser's inequality](https://arxiv.org/abs/1303.3539) now says a two-point factor contributes at least one to growth, and a four-point factor contributes at least three.

Join two factor copies if they have different inverse classes. Each matched pair has four distinct subset products and hence adds one to the usual growth bill. There cannot be \(s\) disjoint such pairs since then \(|D|\ge1+k+s=r+1\). In the complete multipartite graph on inverse classes the largest matching has size \(\min(\lfloor k/2\rfloor,k-M)\), where \(M\) is the largest class size: if a class is larger than half, match every outside vertex to it; otherwise order the vertices by classes and pair across the two floor-half blocks, leaving one vertex out if necessary. As \(k\ge2s\), this yields \(M\ge k-s+1=r-2s+1\).

Let the largest class be \(\{a,a^{-1}\}\). If it were square, its partial products would form a progression of \(M+1\) distinct squares, since its order is \(r\) and \(M<r\). Adding the nonsquare factor makes a disjoint translate. Each remaining copy then contributes at least one, so \(|D|\ge 2(M+1)+(k-M-1)=k+M+1>r\), a contradiction. If \(a=-1\), there is already an opposite pair. Thus \(a\) generates the full group.

After a translation in the exponent coordinate, write \(D=I+J\) in \(\mathbb Z/(2r)\), where \(I=[0,M]\) and \(J\) consists of subset sums of the other exponents. Two translated copies \(I+x,I+y\) contain an opposite pair precisely if \(x-y\in[r-M,r+M]\). Hence all pairwise circular distances in \(J\) are at most \(\delta=r-M-1\le2s-2<2r/3\). Translating one member to zero and lifting in \([-\delta,\delta]\) shows that \(J\) fits an arc of length \(\delta\): any difference exceeding \(\delta\) in those lifts would have to be at least \(2r-\delta>2\delta\), which is impossible.

Now invert each outside factor with negative least logarithm. This only translates \(J\), and the new steps are nonnegative and at most \(\delta\). The ordered partial sums follow these steps inside the short arc; they cannot jump the long complementary gap, which exceeds \(\delta\). Therefore the sum of these outside steps is at most \(\delta\), and the total absolute weight, including \(M\) unit steps, is at most \(M+\delta=r-1\).

## Replay and limit

The [standalone replay](https://github.com/eliottcassidy2000/math/blob/57ffc16ef1435c7b76a4ba97dde1002b1d0973cb/04-computation/erdos_straus_safe_prime_short_arc_replay.js) checks 320,968 multisets of active inverse classes at \(r=3,5,11\) in the stated range, and 6,000 additional test words at larger safe primes. Replacing any one exponent by its negative only translates the subset-sum set, so it suffices in the exhaustive test to use the representatives \(1,\ldots,r\).

Outside this range the formula is not unconditional: for \(m=23\), the five exponents \((1,1,8,8,8)\) are opposite-free but fit no generator's total-weight budget. For example \(a=5\) is a primitive root mod 23 and these are factor copies of \(5^2\cdot131^3\). The square direction has overtaken the nonsquare majority, and a different certificate is needed.

The graph move is a matching of different inverse directions, not a count of distinct named factors. The final obstruction is a single short arc in a marked coordinate. This is an inverse theorem for a *given* Erdős–Straus port, not a way to force a near-critical port for every input prime, so it does not settle [Erdős #242](https://www.erdosproblems.com/242).
