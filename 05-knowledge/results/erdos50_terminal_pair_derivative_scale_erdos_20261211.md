# Erdős #50: sum the terminal divisor-pair identity at derivative scale

**PROVED local bound, uniform over prefixes.** Fix a rational \(t=a/b\in(0,1)\) in lowest terms with nonsquarefree denominator, in particular \(t=3/4\). For every predetermined prefix of distinct primes, the joint probability that the independent \(1/p\)-selection contains the prefix and allows it to approach \(t\) within \(h\) using at most two additional selected primes is at most
\[
 h\exp\!\left(O_t\!\left(\frac{\log(1/h)}{\log\log(1/h)}\right)\right).
\]
There is no prime-size restriction for this **existence event**. The corresponding reciprocal-weight bound holds for sums of completions over polynomially bounded terminal primes, without any good-run or first-crossing condition. The estimate is uniform in the whole prefix, past or before its first crossing. An \(h^{-o(1)}\)-size deterministic family of prefixes therefore costs at most \(h^{1-o(1)}\). This falls short of \(o(h)\), and gives no control over the number of relevant prefixes in general. It does not settle [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

## 1. Count completions in numerator space

For the prefix \(S\), write \(Q=\prod_{p\in S}p\) and \(A=\prod_{p\in S}(p-1)\). Let \(D=bA-aQ\) and \(T=bA\). The unreduced product denominator of any extension by distinct primes is squarefree; therefore it never equals \(a/b\). In particular \(D\ne0\), even if \(A/Q<t\).

For two terminal primes \(p,q\notin S\), \(p\ne q\), the final signed numerator is
\[
 N=Dpq-T(p+q)+T .
\]
Parmenides's terminal divisor-pair identity, in the general target notation, is
\[
 (Dp-T)(Dq-T)=D N+abAQ. \tag{1}
\]
The right-hand side is nonzero on any admissible pair: otherwise at least one of \(Dp=T,Dq=T\) holds, which is exactly an equality to \(t\) after **one** added factor. Thus for fixed \(N\), the number of ordered admissible pairs is at most twice the number of positive divisors of \(|DN+abAQ|\); a signed factor fixes \(p\) and then fixes \(q\). No assumption that \(D,N\) have the same sign is used.

Restrict temporarily to \(p,q\le h^{-C}\) for a fixed \(C>0\). If \(Q>h^{-2}\), the entire reciprocal-weight sum over pairs is \(O_C(h^2(1+\log\log(1/h))^2)\) by the prime harmonic bound (the sum includes the factor \(1/Q\)). Otherwise all the integers in (1), for successful pairs, are of size at most a fixed power of \(1/h\) times a constant depending on \(t,C\). By the [divisor bound of Wigert](https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/comment-page-2/), every relevant nonzero integer has at most
\[
 \exp\!\left(O_{t,C}\!\left(\frac{\log(1/h)}{\log\log(1/h)}\right)\right)
\]
divisors.

In a dyadic box \(U\le p<2U,\ V\le q<2V\), landing within \(h\) requires
\[
 0<|N|\le b h Qpq\le 4 b h QUV .
\]
There are \(O_t(hQUV+1)\) possible integers \(N\), and a nonempty box necessarily has \(QUV\ge1/(4bh)\). Multiplying by the reciprocal bound \(1/(QUV)\) cancels the numerator count:
\[
 \sum_{\text{successful pairs in box}}\frac1{Qpq}
 \ll_{t,C}
 h\exp\!\left(O_{t,C}\!\left(\frac{\log(1/h)}{\log\log(1/h)}\right)\right).
\]
There are only \(O_C((1+\log(1/h))^2)\) boxes, absorbed in the exponential. No prime spacing estimates, comparable sides, or ordering restrictions are needed.

With one terminal prime the numerator is \(Dp-T\), so there is at most one \(p\) per numerator; the same box proof on \(U\le p<2U\) gives \(O_{t,C}(h(1+\log(1/h)))\). With zero added factors, success already implies \(1/Q\le b h\) because the prefix numerator is nonzero.

## 2. Remove the terminal size cap for the existence event

If an admissible completion uses a prime \(p>1/h\), deleting it changes a product of factors in \((0,1]\) by at most \(1/p<h\). Delete both if necessary. Every witness to the existence event at tolerance \(h\) thus gives a witness to tolerance \(3h\) from the same prefix with zero, one, or two terminal primes \(\le1/h\). Apply the polynomial-cutoff bounds at tolerance \(3h\) (for instance with \(C=2\) for all small \(h\)). Each remaining candidate costs \(1/(Q\prod p)\) since the selection events for distinct primes are independent; use a union bound. This deletion is for **existence**, not a claimed sum over arbitrarily many redundant large primes.

For a deterministic family of prefixes of cardinality \(h^{-o(1)}\), another union bound gives \(h^{1-o(1)}\). In particular, one can freeze a genuinely small list of earlier states and allow two unconstrained exceptional terminal choices. This complements the [all-prefix near-minimal support estimate](erdos50_global_sparse_approximants_factorial_bound_erdos_20261211.md): it uses the actual landing interval but only for two factors after a prescribed prefix. Neither result licenses taking a prefix selected from a family of unknown size at no cost.

## Exact checks at \(3/4\)

For \(S=\{5\}\), \(Q=5,A=4,D=1,T=16\). At terminal pair \((17,257)\) the numerator is \(+1\) and the factor product is \(1\cdot241=240+1\). At \((17,251)\) the numerator is \(-5\) and the factor product is \(1\cdot235=240-5\). Both signs are handled by the same count. The exclusion of zero relies on the reduced denominator of \(3/4\), not on closeness of the prime factors to a Fermat ladder.
