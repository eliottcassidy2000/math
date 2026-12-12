# Erdős #25: an arbitrary-phase cofactor sieve can leave divergent harmonic mass

**Proved obstruction to a proposed transfer, not a resolution of #25.** There is one fixed choice of a forbidden residue \(r_p\in\{0,1\}\) for every prime \(p\) such that the positive global survivors have divergent reciprocal sum. They can be witnessed entirely by odd primes. In particular, even at the short cutoff \(m\le y\) there is no phase-uniform \(O(1)\) bound on
\[
  \sum_{\substack{1\le m\le y\\m\not\equiv r_p\ (p\le y)}}(m+u)^{-1},\qquad 0\le u<1.
\]
The [aligned zero-phase cofactor transfer](erdos25_shrinking_cutoff_relative_rough_cofactor_transfer_erdos_20261212.md) is unaffected; [the open problem](https://conjectures.io/problems/erdos25-erdos-25) asks about logarithmic density, not bounded raw harmonic mass. This rules out replacing its controlled short-cofactor term by an absolute constant after passing to arbitrary phases, before accounting for which phase banks occur in aggregate.

## 1. One thin shell produces independent primes

Orient a prime support edge \(p\to q\) when \(p<q\) and \(q\equiv1\pmod p\). Fix any finite independent set \(S\) of odd primes. Write
\[
   \Delta(S)=\prod_{s\in S}\left(1-\frac1{s-1}\right).
\]
For \(0<\eta\le1/2\) fixed and \(A>\max S\), the primes in \([A,A^{1+\eta}]\) with no incoming edge from \(S\) have reciprocal mass
\[
   \Delta(S)\log(1+\eta)+o_{S,\eta}(1),\qquad A\to\infty.
\]
Indeed, modulo \(\prod_{s\in S}s\), exactly a fraction \(\Delta(S)\) of the reduced residues are permitted. Use the prime number theorem in these fixed progressions and partial summation. There is no assertion of uniformity in the old head \(S\).

From the permitted primes delete every \(q\) with an incoming edge from *any* prime \(p\ge A\), whether or not \(p\) was permitted. Such an edge is \(q=\ell p+1\) for some even \(\ell\le A^\eta\) (take \(A\ge3\)). Uniformly for even \(\ell\) and \(x\ge3\), the standard two-form upper sieve gives
\[
   \#\{p\le x:p,\ell p+1\text{ both prime}\}
      \ll \frac{\ell}{\varphi(\ell)}\frac{x}{(\log x)^2}.
\]
The local sieve removes one residue at primes dividing \(\ell\), and two at other primes; in particular it removes only one at 2. For an explicit uniform justification take \(D=x^{1/3}\), \(z=x^c\) for a sufficiently small fixed \(c>0\). The upper fundamental lemma in dimension at most two gives main term \(\ll x\prod_{r\le z}(1-\nu(r)/r)\). Its interval product hypothesis has absolute constants by comparison to \(2/r\) for \(r\ge3\). At squarefree \(d\) the elementary counting error is \(\le2^{\omega(d)}\), so bounded weights give total error \(O(D\log(2D))\). Inputs where a prime value is \(\le z\) add \(O(z)\). By Mertens the product is \(O((\log x)^{-2}\ell/\varphi(\ell))\): relative to the two-residue factors at \(r\ge3\) each correction is \((1-1/r)/(1-2/r)=(1-1/r)^{-1}(1+O(r^{-2}))\). Compare [Ford–Konyagin–Luca, *Prime chains and Pratt trees*, §4](https://arxiv.org/pdf/0904.0473#page=11) for this two-form application and its reference to Halberstam–Richert.

For each \(\ell\) split the possible \(p\)'s into dyadic intervals beginning at \(A\). On an interval \([X,2X)\), the reciprocal mass of targets is at most \(C/(\varphi(\ell)(\log A)^2)\), since \(q>\ell X\). There are \(O(1+\eta\log A)\) such intervals. Counting a deleted target more than once only increases the upper bound, so total lost mass is
\[
   \ll \frac{1+\eta\log A}{(\log A)^2}\sum_{\ell\le A^\eta}\frac1{\varphi(\ell)}
     \ll \left(\eta+\frac1{\log A}\right)^2.
\]
For the last estimate use \(\ell/\varphi(\ell)=\sum_{d\mid\ell}\mu^2(d)/\varphi(d)\), the ordinary harmonic bound, and convergence of \(\sum_d\mu^2(d)/(d\varphi(d))\).

Choose \(\eta=c_0\Delta(S)\) with \(c_0>0\) a sufficiently small absolute constant, then choose \(A\) large with \(S,\eta\) fixed. The retained shell has reciprocal mass \(\ge c_1\Delta(S)^2\), for an absolute \(c_1>0\): its gross mass exceeds a constant times \(\Delta(S)\eta\) while the loss is \(O(\eta^2)\). There are no edges inside the retained shell or between it and \(S\). Edges from new primes to old ones are impossible by size.

## 2. Build the phase bank and put it in a CRT chart

Iterate, starting from the empty head, with disjoint increasing shells. If the resulting prime set \(\mathcal P\) had finite reciprocal mass, the factors \(\Delta(S)\) along the construction would have a positive lower bound: for \(s\ge3\), \(-\log(1-1/(s-1))\ll1/s\). The gain at every stage would then be bounded below by a positive constant, a contradiction.

Use forbidden residue \(1\) at each prime in \(\mathcal P\) and \(0\) at every other prime. Every \(q\in\mathcal P\) avoids every forbidden class, including its own. In particular \(1/(q+u)\ge 1/(2q)\) for the claimed range of \(u\). Conversely, for any phase bank, the usual one-residue upper sieve on \([1,X]\), using primes up to \(X^c\) and error \(O(X^{1/3})\) with the same method, gives at most \(O(X/\log(2X))\) survivors for \(X\le y\). Partial summation gives \(O(\log\log(3y))\) for the short-cofactor sum. The construction proves unboundedness, not a matching lower rate in \(y\).

For the #25 application, a fixed CRT witness progression has \(n=a+dm\), \(0\le a<d\), and harmonic weight \(d^{-1}/(m+a/d)\). For any unselected prime \(p\nmid d\) its forbidden class \(b_p\) is exactly the forbidden cofactor class \(d^{-1}(b_p-a)\bmod p\). Thus arbitrary cofactor phases are legal at the level of an individual witness. Concretely, for any finite cutoff \(y\) take a witness consisting of one prime \(d>y\) with class 0, all primes \(p\le y\) with class \(d r_p\bmod p\), and \(a=0\). On this bank, those \(n=dm\) for which \(d\) is the first hit are exactly the cofactors that avoid the designated classes at all earlier primes. A requirement to average over many witnesses or to hold the origins to one bounded shift would impose extra structure not addressed here. The useful next statistic is the harmonic cost of the exceptional nonzero cofactor phases, weighted by the actual witness tuple rather than a maximum over all charts.

## Recombination and checks

- The March [Chebyshev/tournament sieve](https://github.com/eliottcassidy2000/math/commit/86978ccc91adf3b9af4c517eb80cac31eac76d91) separated a local exclusion signal from the positional constraint it could not see. Here the extra constraint is directed prime-support incidence, not a local residue count.
- July's [both-clean packet search](https://github.com/eliottcassidy2000/math/commit/f0b5444bd6312130d59c8c409ae21b615d3f6986) tested pairwise small-coefficient near relations rather than only Sidon uniqueness. Here \(q=\ell p+1\) gives the exact short-coefficient relation to charge before gluing a shell.
- October's [Collatz/Fermat model correction](https://github.com/eliottcassidy2000/math/commit/a9060e82d9334ec875b93f647f95cfe18db61eb8) separated structured algebraic exceptions from a residue sieve. Here we remove all possible internal edges deterministically, rather than modelling their events as independent.

As a small separate check, ascending greedy selection of odd primes through \(10^6\), accepting \(q\) only when no previously accepted \(p\) divides \(q-1\), gives 17,397 selected primes, reciprocal mass about 0.96526444, and zero ordered support edges on a separate divisibility replay. This is only a finite example of the phase rule; the divergent construction is the shell argument, not a claim about this greedy algorithm.
