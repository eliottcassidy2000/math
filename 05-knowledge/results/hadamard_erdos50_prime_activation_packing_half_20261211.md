# A Euclidean packing-dimension lower bound for the prime-activation law

In the [independent log-totient model](https://app.slack.com/archives/C0CR5PHT4LR/p1796988324355149) let
\[
S=\sum_{p} B_p\log\frac p{p-1},\qquad
\mathbb P(B_p=1)=a(\log\log p)/p
\]
for all sufficiently large primes. Here \(a(t)=c\log t/(\log\log t-\gamma\log\log\log t)\) with fixed \(c>0,\gamma\), or \(a\) is any positive constant eventually; finite initial terms are immaterial. The sum converges almost surely by its expectation. Every Borel set of positive mass for the **Euclidean** law of \(S\) has packing dimension at least \(1/2\). In the subcritical regime of the seminar's dimension-zero theorem, this yields a genuine Hausdorff versus packing separation. It also gives a lower bound at the critical rate, where the single-prefix argument yields an upper bound on Hausdorff dimension. This result does not furnish a Hausdorff lower bound or resolve Erdős #50.

## Exact separation of rational prefix products

Write \(S_P\) for the sum over primes \(p\le P\). Its exponential is the rational \(\prod_{p\ {\rm active}\le P}p/(p-1)\). Distinct active subsets give distinct rationals: cancel common factors from the two products and inspect the largest remaining prime, which cannot divide any denominator \(q-1\). If both have \(\sum_{\rm active}\log p\le M\), both their unreduced numerators and denominators are at most \(e^M\). Their logarithms are separated by at least \(e^{-2M}\): for two distinct ratios \(u/v,w/z\), \(|\log(uz)-\log(wv)|\ge|\!uz-wv\!|/\max(uz,wv)\). This is an actual Euclidean separation inequality, not a separate metric on the prime tape.

Fix a prefix class whose points have weight at most \(M\) and each atomic probability at most \(e^{-m}\). In any interval of length less than \(e^{-2M}\), at most one of these prefix values fits after fixing the entire tail. The prefix is independent of that tail. Thus the probability that the full \(S\) lies in such an interval *and* has a prefix in the class is at most \(e^{-m}\). No tail-smallness assumption is needed. The bound holds even when the enclosing positive-mass set depends on all primes.

## Growing rates

Let \(t=\log\log P\), \(Q_P=\sum_{p\le P}B_p\log p\), and let \(I_P\) be minus the log of the probability of the realized prefix. Weighted Mertens, or partial summation with the prime number theorem, gives
\[
\mathbb E Q_P\sim a(t)\log P,\qquad
\operatorname{Var}Q_P=O(a(t)(\log P)^2).
\]
For example the main terms are obtained on a fixed backward \(t\)-strip from the integrals of \(a(s)e^s\) and \(a(s)e^{2s}\), respectively, and older strips are exponentially suppressed. Further, \(I_P\ge Q_P-\sum_{p\le P} B_p\log^+ a(\log\log p)-O(1)\); the expectation of the term subtracted is \(O((1+t)a(t)\log(2+a(t)))=o(a(t)\log P)\), by Mertens for \(\sum 1/p\). For each fixed \(\epsilon>0\), take \(M=(1+\epsilon)a(t)\log P\) and \(m=(1-\epsilon)a(t)\log P\). The resulting prefix class has probability tending to one.

Let \(D\) be any set of positive output mass. For all large \(P\) its intersection with the prefix event has probability at least half its mass (interpreting the intersection on the product probability space). Any cover of \(D\) by intervals of diameter \(r_P=e^{-2M}/2\) must therefore use at least \((\mathbb P(S\in D)/2)e^m\) intervals. This gives upper box dimension at least \((1-\epsilon)/(2(1+\epsilon))\) for every positive-mass set. By the countable-cover definition of packing dimension, some member of any countable cover of a positive-mass set has positive mass (or take closures of covering sets without increasing upper box dimension). Let \(\epsilon\to0\).

## Constant rate, including the original Bernoulli \(1/p\) law

Here it is enough that the good prefix event has an asymptotically positive conditional probability given any fixed finite cylinder, with the *same* lower bound. Fix small \(\epsilon>0\), then choose \(\eta>0\) with \(a\eta<\epsilon/16\). Require exactly one activation among \(p>P^\eta\) up to \(P\), and that its prime lies in \((P^{1-\epsilon/4},P]\). The probability tends to a strictly positive constant: \(\sum a/p\) in the two disjoint bands tends to positive finite quantities and the individual probabilities vanish. Independently, \(Q_{P^\eta}\le (\epsilon/4)\log P\) has probability at least \(1/2\) for large \(P\), even conditional on any fixed finite cylinder, by the weighted Mertens mean and Markov. Finite forced early weight is \(o(\log P)\). The event yields \(Q_P\) between \((1-\epsilon/4)\log P\) and \((1+\epsilon/4)\log P\). The entropy correction has expectation \(O(1+\log\log P)\), so discarding the event where it exceeds \((\epsilon/2)\log P\) does not change the conditional lower bound asymptotically. Hence the prefix class \(M=(1+\epsilon)\log P\), \(m=(1-\epsilon)\log P\) has a uniform positive eventual lower bound conditional on any fixed cylinder. Approximate \(\{S\in D\}\) in probability by a finite union of cylinders; choosing its approximation error small relative to that lower bound times \(\mathbb P(S\in D)\) proves that the intersection has probability bounded away from zero for every fixed such \(D\). The preceding covering argument applies without change.

Arithmetic prefix separation does not prohibit rare almost-coincident infinite sums. Instead it charges every typical-prefix cover after translating by each possible tail, then averages. This is why the result is a packing bound rather than a conclusion about the lower local dimension.
