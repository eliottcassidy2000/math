# Erdős #50: a global weighted bound for near-minimal prime approximants

**PROVED, near-minimal support only.** Put \(K=\lceil\log_2\log(1/h)\rceil\), and select primes independently with probability \(1/p\). For fixed \(D\ge0\), the probability that the selected primes **contain any finite subset** of size at most \(K+D\) whose totient product is within \(h\) of \(3/4\) is at most
\[
  \exp\{-K\log K+O_D(K)\}\qquad(h\longrightarrow0).
\]
The same bound holds for the sum of reciprocal weights of the selected *first-crossing prefixes* that can witness this event. This accounts for every possible starting prefix and for interrupted good runs. It is not an \(o(h)\) estimate, does not apply to large support, and does not settle [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

## 1. A joint path budget for growth and the integer numerator

Refine the [near-minimal support stability argument](erdos50_near_minimal_prime_support_stability_erdos_20261211.md). In a putative witness, list the primes increasingly; 2 is impossible for \(h<1/16\). At a prefix, put \(A=\prod(p-1)\), \(Q=\prod p\), \(P=A/Q\) and \(R=4A-3Q\). While \(Q<1/(8h)\), monotonicity and odd denominator imply that \(R\ge1\), and that the remaining product must lower \(P\) by at least \(R/(8Q)\). This follows from \(P-3/4=R/(4Q)\) and \(4hQ<1/2\le R/2\). The change in product is bounded above by the sum of the remaining reciprocal primes. Hence there is a least \(\ell\) such that the \(\ell\)-th remaining prime is at most \(16Q\ell^2/R\); otherwise the reciprocal sum is \(<R\zeta(2)/(16Q)<R/(8Q)\). Consume those \(\ell\), then stop at the first block crossing \(Q\ge1/(8h)\). Write \(j\) for the stopping index.

For a singleton step with prime \(p\), define its deficits
\[
 \delta=\bigl(1-\log p/\log Q\bigr)_+,\qquad
 \xi=\log R/\log Q \quad (Q>1);
\]
use zero for both at \(Q=1\). They are in \([0,1]\) because \(1\le R\le Q\). Put \(E\) equal to the number of primes consumed in multi-prime blocks, plus the sum of \(\max(\delta,\xi)\) over singletons. With absolute \(c>0\),
\[
 \log Q_{\rm stop}\ll 2^j e^{-cE},\qquad
 E+(k-j)\ll 1+k-\log_2\log(1/h), \tag{1}
\]
where \(k\) is the size of the witness and \(j\le k\).

Indeed for \(W_u=2^{-u}\log Q\) at consumed index \(u\), a singleton multiplies the old \(W\) by at most \(1-\max(\delta,\xi)/2\), with additive error at most \(\log16/2^{u+1}\). For the prime deficit use its definition: if \(p>Q\) its excess is at most \(\log16\). For the numerator deficit use \(p\le16Q/R\). A block of \(\ell\ge2\) multiplies \(W\) by at most \((\ell+1)/2^\ell\le(\sqrt3/2)^\ell\), with additive error \(\ell\log(16\ell^2)/2^{u+\ell}\). Take \(c=\log(2/\sqrt3)<1/2\). Factoring \(e^{-cE}\) from the unrolled recurrence multiplies each additive term ending at \(v=u+\ell\) by at most \(e^{cv}\), so the remaining sum converges uniformly. At the stop \(\log Q\ge\log(1/h)-\log8\); taking logarithms proves (1), enlarging the absolute constant for bounded \(K\). At all block boundaries the unweighted recurrence also gives \(\log Q\ll 2^u\); that bound holds for every path respecting just the upper bounds \(p\le16Q\ell^2\), regardless of whether it ever lands.

## 2. Sum over interrupted paths from the beginning

For \(k\le K+D\), (1) gives \(j=K+O_D(1)\) and \(E=O_D(1)\). Call a step good if it is a singleton with \(\delta\le1/2\); all other steps are exceptional. There are \(O_D(1)\) primes in exceptional steps, because each slow singleton contributes \(>1/2\) and every multi-prime entry contributes one. Sum over all block patterns with \(j=K+O_D(1)\) and this many exceptional entries; there are \(K^{O_D(1)}\) patterns. This does not select a favorable starting prefix or assume independence conditional on such a selection.

For a good transition at \(Q\ge3\), introduce the reciprocal weight
\(p^{-1}\exp(-K\delta)\). For \(0\le x\le1/2\), the reciprocal mass of the primes with \(\delta\le x,\ p\le16Q\) is \(O(x+1/\log Q)\), by [Mertens's second theorem with its remainder](https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/). Indeed the endpoints are \(Q^{1-x}\) and \(16Q\), giving \(-\log(1-x)+O(1/\log Q)\); including a possible prime at the lower endpoint preserves the bound. Integration by parts against \(\exp(-Kx)\), including the mass where \(\delta=0\), therefore gives total tilted transition weight
\[
 O\bigl(K^{-1}+(\log Q)^{-1}\bigr). \tag{2}
\]
For \(Q=1\) use the bounded reciprocal weight of primes up to 16. Each good step at \(Q>1\) raises \(Q\) to at least \(Q^{3/2}\), and all other steps increase \(Q\). After \(O(\log K)\) good steps, (2) is uniformly \(O(1/K)\); before that it is \(O(1)\).

At an exceptional block of \(\ell=O_D(1)\) primes, discard the tilt and the landing restrictions. The reciprocal transition weight is bounded by
\[
 \left(\sum_{p\le16Q\ell^2}\frac1p\right)^\ell\ll_D (1+K)^\ell
\]
because \(\log Q\ll 2^u\) at its start. Iterating these **uniform per-prefix** bounds over any fixed block pattern gives total tilted weight at most
\[
 K^{O_D(1)}\,C^{K+O_D(1)}\,K^{-K+O_D(1+\log K)} .
\]
Removing the tilt costs at most \(\exp(O_D(K))\), since the sum of good deficits is bounded by \(E\). Summing over block patterns proves \(\exp(-K\log K+O_D(K))\) for the reciprocal weight of possible successful prefixes. In the independent prime model each such prefix occurs with probability exactly its reciprocal weight: its primes are distinct and only inclusion is required. Every successful subset has one of these prefixes, so the union bound proves the asserted probability without conditioning on any observed start.

The scale here is \(\exp(-\Theta(\log\log(1/h)\log\log\log(1/h)))\), still much larger than \(h\). The missing step is to exploit the **actual final target interval**, particularly at exceptional late blocks, rather than just charging all prefixes whose denominator grows fast enough.
