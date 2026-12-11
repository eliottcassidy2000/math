# Erdős #17: near-critical cluster fringes must evade rainbow pairings

**Proved structural obstruction.** In the greedy compositeness CRT test for a cluster prime, two surviving upper offsets can share one later prime if they agree modulo it. A matching with distinct prime labels saves a definite amount of the modulus budget. As a consequence, a cluster fringe near the known counting threshold has a large set of residual offsets whose pair differences avoid almost every prime in a specified intermediate band. This is not a new unconditional counting exponent or an answer to [Erdős #17](https://conjectures.io/problems/erdos17-erdos-17).

A cluster prime \(p\) represents each positive even integer at most \(p-3\) as a difference of two primes at most \(p\), in [Elsholtz's definition](https://www.math.tugraz.at/~elsholtz/WWW/papers/papers13clusteractarith.pdf). Follow the [greedy prime-by-prime CRT proof](https://github.com/eliottcassidy2000/math/commit/12ed80ec5de674557e622d6684fb8046ba9b8405): for a horizon \(t\), let \(A=\{p-q:q\in[p-t,p]\text{ prime}\}\). If \(p\) is cluster, each odd \(b\in[3,t]\) has \(b-a\) prime for at least one \(a\in A\), since \(p-b\) is one of the required differences.

## 1. A weighted cost for the residual graph

Put \(H=\log t\), \(L=H/\log H\), and \(y=H/(\log H)^2\). Assume \(p-t>y\) and \(|A|=O(H)\), with the implied constant fixed. For each odd prime at most \(y\), constrain \(b\) to a most frequent residue among the offsets not yet captured, and remove all offsets it captures. Fix any way of breaking ties. Let \(S\) be the surviving offsets and \(r=|S|\).

Fix \(0<\delta<1\). Make a colored graph on \(S\): put an edge with label \(\ell\) between distinct offsets \(a,a'\) whenever \(\ell\) is prime, \(2H<\ell\le H^{2-\delta}\), and \(\ell\mid a-a'\). Several labels can occur on one pair. Let \(m\) be the maximum number of disjoint pairs with distinct chosen labels.

For any cluster prime satisfying the conditions, uniformly as \(t\to\infty\),
\[
                       r-\delta m\ \ge\ (1-o(1))L. \tag{1}
\]
Indeed, if \(r-\delta m\le(1-\epsilon)L\) for a fixed \(\epsilon>0\), assign one prime to each matched pair and take \(b\) equal to their joint residue for that prime. Assign distinct primes in \((y,H]\) to the \(r-2m\) unmatched offsets and use their respective residues. The prime number theorem gives \((1+o(1))L\) such primes, enough since \(r-2m\le r-\delta m\). These assigned primes are disjoint from both earlier sets of primes. Require that \(b\) be odd. By CRT the choices are feasible and the logarithm of the modulus is at most
\[
 \log2+\vartheta(y)+(r-2m)\log H+(2-\delta)m\log H
 \le(1-\epsilon+o(1))H .
\]
The last modulus therefore leaves a positive power of \(t\) candidate integers \(b\in[3,t]\). For each offset exclude the at most one candidate for which \(b-a\) equals its assigned prime. There are only \(O(H)\) such exceptions. The remaining \(b\) has no prime \(b-a\): every positive such difference is a proper multiple of an assigned prime, and a nonpositive one is not prime. This contradicts the cluster condition. The count of exceptional choices covers the early captured offsets as well as the residual ones. This proves (1), with errors depending on \(t\) and fixed parameters but not on the cluster prime.

## 2. What must survive near the threshold

The earlier greedy bound uses the fact that \(A\) avoids \(p\bmod\ell\) for \(\ell\le y\), since its upper primes exceed \(y\). Hence
\[
 r\le |A|\prod_{3\le\ell\le y,\ \ell\ {\rm prime}}
              (1-1/(\ell-1))
   =(2e^{-\gamma} C_2+o(1))\,|A|/\log H ,
\]
where \(C_2=\prod_{\ell>2}(1-1/(\ell-1)^2)\). Write \(K=2e^{-\gamma}C_2\). If a sequence of cluster fringes satisfies \(|A|\le(1/K+\eta+o(1))H\) for fixed \(\eta\ge0\), then
\[
 m \le (K\eta/\delta+o(1))L.
\]
Delete the \(2m\) endpoints of a maximum rainbow matching and discard its \(m\) prime labels. On the remaining offsets every unused prime in the band gives distinct residues, because an available equal-residue pair would extend the matching. In particular at the critical size \(|A|\le(1/K+o(1))H\), there are \((1+o(1))L\) residual offsets whose pair differences are divisible by none of the band primes except for a common exceptional list of \(o(L)\) prime labels.

**Finite arithmetic check.** In the [previous ten-offset fixture](https://github.com/eliottcassidy2000/math/commit/12ed80ec5de674557e622d6684fb8046ba9b8405), relative to \(p=1000000007\), the pairs \((0,70),(78,246),(124,256)\) have distinct labels \(5,7,11\), respectively. The differences are \(70,168,132\), and all six upper values \(p-a\) are prime. This is a small matching witness, not a claim that the fixture is a whole fringe at any specified threshold.

The remaining analytic step is to turn the no-rainbow-pair condition into an improvement in the count of candidate fringe layouts, or to show that almost-full surviving sets necessarily admit many differently labeled pairs. The conclusion above does not assert either.
