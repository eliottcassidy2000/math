# Erdős #40: one common prime-deletion budget for sparse CRT charts

Continue [Shannon's conductor form of the large sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1797028050782069). A sparse joint chart gives a constraint on a single fractional allocation across primes. In particular sparse charts cannot be spread over arbitrarily many disjoint prime families, even when the product of all chart moduli is enormous.

Let \(A\subseteq[1,N]\), \(M=|A|>0\), \(r_s=|\{(a,b)\in A^2:a+b=s\}|\), and \(r_s\le R\). Put \(T=\sum_s r_s^2\). For an integer cutoff \(H\ge2\), define
\[
 B_H=\left(2N-1+H(H-1)\right)\frac{T}{M^4}-1 .
\]
Using only \(R\), one can substitute
\[
 T\le
 \begin{cases}
 RM^2-(R-1)M,&R\text{ even},\\
 (R-1)M^2+RM,&R\text{ odd}.
 \end{cases}
\]
Let \(K_q=|A\bmod q|\). There are nonnegative prime weights \(w_p\), \(p\le H\), with \(\sum w_p\le B_H\) and, **simultaneously for every \(2\le q\le H\)**,
\[
 \sum_{p\mid q}w_p\ \ge\
 b_q:=\left[q\left(\frac2{K_q^2}-\frac1{K_q^3}\right)-1\right]_+.
\]
Powers of a prime appear just once in that sum. Equivalently, for any fractional packing of moduli \(u_q\ge0\) with \(\sum_{q:p\mid q}u_q\le1\) at every prime, one has \(\sum_q u_qb_q\le B_H\). The same conductor allocation works for every packing; no CRT product bound across the family is required.

## Proof of the support cost and of the common allocation

Let \(f(a)\) be the probability mass of \(A\bmod q\), with support size \(K_q\). Distinct ordered pairs obtained by reversing an unordered pair always give the same sum. Hence
\[
 \sum_s (f*f)(s)^2\ge
 2\Big(\sum_a f(a)^2\Big)^2-\sum_a f(a)^4.
\]
For a probability vector of fixed support size \(K\), the expression on the right is minimized by the uniform vector. For example its difference of coordinate derivatives at \(x,y\) is \(4(x-y)(2\sum f^2-x^2-xy-y^2)\), whose bracket is nonnegative. Averaging any unequal pair can only decrease it, giving \(2/K^2-1/K^3\). Thus the chi-square sum-energy \(E(q)=q\sum(f*f)^2-1\) is at least \(b_q\), including the positive part because chi-square is nonnegative.

Write \(C(d)\) for the total fourth power of the Fourier readings of the uniform measure on \(A\) at reduced fractions of denominator \(d\). Parseval gives \(E(q)=\sum_{d\mid q,d>1}C(d)\). On the integer sum distribution, the [Montgomery–Vaughan large sieve](https://doi.org/10.1112/S0025579300004708) gives \(\sum_{2\le d\le H}C(d)\le B_H\). Its length is \(2N-1\); reduced fractions with distinct denominators up to \(H\) are separated by at least \(1/(H(H-1))\), and equal-denominator gaps are at least \(1/H\). Include frequency zero and remove its unit contribution. For the optional parity improvement on \(T\), exactly \(M\) occupied sums have odd \(r_s\): the diagonal pairs are the only unpaired representations. When \(R\) is even each such sum costs at least \(R-1\) in \(r_s(R-r_s)\). When \(R\) is odd use \(R-1\) on the other sums and \(R\) on these \(M\) summands.

Assign each exact conductor \(d>1\) to any one prime factor of \(d\), and give that prime its mass \(C(d)\). Every conductor dividing \(q\) is then charged to a prime dividing \(q\); no mass was charged twice. This proves the allocation and the dual packing statement.

## A simultaneous deletion result

Fix \(r\ge1\) and \(\kappa<\sqrt2\). For all sufficiently large \(q\), the condition \(K_q\le\kappa\sqrt q\) forces \(b_q\ge\delta\), for any fixed \(\delta<2/\kappa^2-1\). Discard the primes with \(w_p\ge\delta/r\), at most \(rB_H/\delta\) primes. Then **every** remaining modulus \(q\le H\) having at most \(r\) distinct prime divisors and sufficiently large \(q\) satisfies \(K_q>\kappa\sqrt q\). This is one common deletion set, not a different discard per marginal or per pair. Also any collection of pairwise coprime sparse moduli, regardless of the number of prime factors, has size at most \(B_H/\delta\).

For \(H\asymp\sqrt N\), bounded \(R\) and \(M\asymp\sqrt N\), the deletion count is bounded for fixed \(r,\kappa\). The assertion is a restriction on hypothetical bounded-representation sets, not a proof that such sets yield enough sparse charts to settle Erdős #40.
