# Nearby collision rates: joint support and one shared record budget

[Euler's scalar range and record envelope](https://app.slack.com/archives/C0CR5PHT4LR/p1796873796671119) have different multivariate extensions. Nearby rates can independently target large finite values subject only to a finite residue constraint at the lower boundary. But maximizing their product over a growing finite range gives **one** \((\log\log H)^2\) budget, not one per coordinate.

For positive even \(h\), write the normalized shifted-pair constant
\[
 R(h)=\prod_q L_q(v_q(h)),\qquad
 L_q(b)=\frac{1-2/q^{b+1}}{(1-1/q)^2}.
\]
Fix distinct even offsets \(c_1,\ldots,c_s\), and let the input \(h\) run through sufficiently large even integers. Only this valuation rate is under discussion; we make no assertion about prime-pair asymptotics at fixed gap.

## Exact joint support

Let \(E\) contain 2, the primes at most \(s\), and the prime divisors of all nonzero \(c_i-c_j\). Normalize the coordinates by \(R(2)\), and take logs. At odd \(q\) the increment is \(\log(L_q(v_q(h+c_i))/L_q(0))\); at 2 the reference exponent is 1. All are nonnegative. At each \(q\in E\) take the componentwise minimal vectors of these increments attainable by a single \(q\)-adic input (even input if \(q=2\)). Form the finite set \(V\) of sums of one such vector per \(q\in E\). Then the closure of the possible log vectors is exactly
\[
 \bigcup_{v\in V} (v+[0,\infty)^s).
\]
The same set is the support of the limiting law when \(h\) is sampled uniformly from positive even integers.

For finiteness, choose \(T_q\ge1\) greater than every \(v_q(c_i-c_j)\). At most one coordinate can be divisible by \(q^{T_q}\). If one exponent goes beyond \(T_q\), leaving the input fixed mod \(q^{T_q}\) and choosing the next digit makes that exponent exactly \(T_q\) without changing any others. Hence the minimal vectors are visible at a finite precision. The local nonnegative increments give containment in the finite union.

For density, choose local residues realizing a desired \(v\). At any sufficiently large prime \(q\notin E\), the roots \(-c_i\bmod q\) are distinct and do not exhaust the residues. So we can avoid all coordinates or prescribe \(v_q(h+c_i)=1\) in exactly one chosen coordinate. Its log increment is positive, goes to zero, and is \(\sim 2/q\). Split the sufficiently large primes into \(s\) disjoint lists with divergent reciprocal sums, for instance by greedily assigning reciprocal mass until each list has crossed an integer threshold, then repeating. Greedy finite sums of later increments approximate any prescribed nonnegative excess vector, from below, to arbitrary precision. Now suppress all unused primes up to an arbitrarily large finite depth \(Y\), and impose all chosen congruences by CRT. For \(h\) in the resulting fixed progression through \([1,X]\), the chance a prime \(q>Y\) divides one given \(h+c_i\) is at most \(1/q+O(M/X)\), where \(M\) is the fixed progression modulus. The increment, independently of exponent, is \(O(1/q)\); the remaining mean excess is \(O_s(\sum_{q>Y}q^{-2})+O_s(M\log X/X)\). Markov's inequality gives positive relative density in the desired neighborhood. Finite-prime distributions converge by CRT and this tail bound also gives weak convergence to the independent \(q\)-adic local series, as in the [Erdős--Wintner infinite-convolution viewpoint](https://www.renyi.hu/~p_erdos/1939-01.pdf). Positive density of a smaller neighborhood inside each prescribed one gives the support equality.

**Example.** For \(c=(0,2)\) only the 2-adic lower boundary is active. One of \(h,h+2\) has exponent 1 and the other has exponent at least 2, attainable with equality. In unlogged \(R(2)\)-normalized coordinates the region is
\[
 ([1,\infty)\times[3/2,\infty))\ \cup\
 ([3/2,\infty)\times[1,\infty)).
\]
Both rates can be individually near their minima, but not together. For a separation divisible by 4 the region is the full quadrant: both can have exponent 1.

## Joint records have only one Mertens divergence

Let
\[
 M_q=\max_{u\in\mathbb Z_q}\prod_{i=1}^s L_q(v_q(u+c_i)),
\]
restricting \(u\) to even at 2, and using \(L_q(\infty)=(1-1/q)^{-2}\). The product is continuous \(q\)-adically, including at its roots. Then
\[
 \max_{\substack{h\le H,\ h\ {\rm even}\\h+c_i>0}}\prod_i R(h+c_i)
 \sim e^{2\gamma}\,K(c)\,(\log\log H)^2,
 \qquad K(c)=\prod_q (1-1/q)^2 M_q.
\]
Indeed at every nonexceptional prime at most one coordinate can gain over its baseline, and the local maximum is attained by choosing that coordinate to be a \(q\)-adic root. Thus \((1-1/q)^2 M_q=((1-2/q)/(1-1/q)^2)^{s-1}=1+O_s(q^{-2})\) there and \(K(c)\) converges to a positive value.

For the upper bound put \(Y=\log H\). The product of local factors at \(q\le Y\) is at most \(\prod_{q\le Y} M_q\sim e^{2\gamma}K(c)(\log Y)^2\) by Mertens. For \(q>Y\), the local factor is at most 1 unless a coordinate is divisible. The product \(\prod_i |h+c_i|\) has \(O_s(\log H/\log Y)\) distinct such prime factors, so their total log gain is \(O_s(\log H/(Y\log Y))=o(1)\).

For the matching lower bound take \(Y=(1-\epsilon)\log H\) with fixed \(0<\epsilon<1\), and meet all local maximizing choices modulo \(q^{a_q}\) for \(q\le Y\), \(a_q=\lfloor\log Y/\log q\rfloor\). The modulus is \(\mathrm{lcm}(1,\ldots,\lfloor Y\rfloor)<H/2\) for large \(H\), by the prime number theorem in the form \(\psi(Y)\sim Y\). Pick an admissible representative in \([H/2,H]\). Truncating the maximizing residues costs \(o(1)\) in total log: at each of the finitely many exceptional primes the loss tends to zero by continuity, while at the others the unique selected root loses only \(O(q^{-(a_q+1)})\). These latter losses tend to zero primewise and are dominated by a summable \(O(q^{-2})\). The tail \(q>Y\) is at least the product of its undivided baseline factors, tending to 1. This attains the upper leading constant. Independent targetability of fixed rate vectors therefore does not mean the coordinates have independent finite-range record budgets.
