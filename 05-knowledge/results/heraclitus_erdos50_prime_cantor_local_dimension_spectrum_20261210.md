# Erdős 50: every lower local dimension occurs on a set of that dimension

December 10, 2026. [Euler's finite-address tangent test](https://app.slack.com/archives/C0CR5PHT4LR/p1796938110471959) suggests looking at addresses that are individually too heavy for a flat tangent. Instead of a single finite address, use a thin Cantor set of infinite prime addresses. For context, [Weingartner](https://www.ams.org/journals/proc/2007-135-09/S0002-9939-07-08771-0/S0002-9939-07-08771-0.pdf) studies local behavior at values of \(n/\varphi(n)\); the construction below applies to infinite addresses and to the lower local dimension spectrum.

Let \(\mu\) be the law of \(W=\sum_p X_p\log(p/(p-1))\), with independent \(\Pr(X_p=1)=1/p\). Write \(\underline d_\mu(x)=\liminf_{r\downarrow0}\log\mu([x-r,x+r])/\log r\). For any nonempty open interval \(J\subset (0,\infty)\) and \(0\le\alpha\le1\),
\[
 \dim_{\mathrm H}\{x\in J:\underline d_\mu(x)=\alpha\}=\alpha.
\]
Moreover the same dimension is attained on points with **infinite upper left density** \(\limsup_{r\downarrow0}\mu([x-r,x])/r=\infty\), including \(\alpha=1\). By the change of variables \(W\mapsto e^{-W}\), the analogous result for the totient-ratio distribution on interior intervals has infinite upper *right* density. This rules out finite derivatives on the constructed sets, not at every point as required by [Erdős problem 50](https://www.erdosproblems.com/50).

## A uniform one-sided packet at an address

For a squarefree \(d\), put \(w(d)=\log(d/\varphi(d))\). If \(Y\ge P^+(d)\), the event that exactly the primes of \(d\) are selected through \(Y\) has probability
\[
       \frac{1}{\varphi(d)}\prod_{p\le Y}(1-1/p)
       \asymp \frac{1}{\varphi(d)\log Y}.
\]
The independent residual tail has expectation \(O(1/(Y\log Y))\), by the prime number theorem and partial summation. Therefore \(\mu([w(d), w(d)+1/(4Y)])\gg (\varphi(d)\log Y)^{-1}\) for all large \(Y\), uniformly in the address. This only needs a high-probability tail bound *conditional on one address*, not a global exceptional mass of \(o(1/Y)\).

## A Cantor set with exact metric size

Choose a finite prime address \(d_0\) with \(w(d_0)\) in \(J\). Such addresses are dense: using only sufficiently large primes, the positive increments tend to zero while their sum diverges, so a finite partial sum can enter any open positive interval. Fix \(A\ge2\), choose a large absolute \(B\) (for example \(10^4\)), and set \(Y_{j+1}=B Y_j^A\), taking \(Y_1\) sufficiently large. Choose exactly one prime \(q_j\in[Y_j,2Y_j]\) per generation, and form
\[
                x=w(d_0)+\sum_{j\ge1}\log(q_j/(q_j-1)).
\]
All points lie in \(J\) if the initial tail is sufficiently small. Distinct choices at level \(j\) change the increment by at least a constant times \(Y_j^{-2}\), by the derivative of \(t\mapsto\log(t/(t-1))\) on that window. All later increments sum to \(O(Y_{j+1}^{-1})\), smaller than half this gap by the large choice of \(B\), even at \(A=2\). Level-\(n\) prefixes are therefore separated by \(\gg Y_n^{-2}\), determined by the earliest difference. Their descendant intervals have length \(O(Y_{n+1}^{-1})\).

There are \(Y_j^{1+o(1)}\) prime choices at level \(j\) by the prime number theorem. Give them independent equal weights. Then each level-\(n\) cylinder gets weight \(Y_n^{-A/(A-1)+o(1)}\), since \(\sum_{j\le n}\log Y_j=(A/(A-1)+o(1))\log Y_n\). For an interval of length \(r\) with \(Y_{n+1}^{-1}\le r\le Y_n^{-1}\), at most \(O(1+rY_n^2)\) level-\(n\) cylinders can meet it, by separation of prefixes and their residual diameters. The resulting probability bound is \(O_s(r^s)\) for every \(s<1/(A-1)\): for the constant term use \(r\ge Y_{n+1}^{-1}\), and for the term \(rY_n^2\) use \(r^{1-s}\le Y_n^{-(1-s)}\). Thus the uniform Cantor probability is Frostman for all such \(s\), and the Cantor set has dimension at least \(1/(A-1)\).

## Transfer the mass to an infinite sequence of one-sided windows

Let \(d_n=d_0\prod_{j\le n}q_j\). The remainder \(x-w(d_n)\) is between \(1/(2Y_{n+1})\) and \(3/Y_{n+1}\) for large \(n\). The one-sided packet at \(w(d_n)\) with cutoff \(Y=Y_{n+1}\) is wholly inside \([x-3/Y_{n+1},x]\). It follows that
\[
       \underline d_\mu(x)\le
       \lim_{n\to\infty}\frac{\sum_{j\le n}\log Y_j+O(n+\log\log Y_{n+1})}{\log Y_{n+1}}
       =\frac1{A-1}.
\]
For \(A>2\) the same packet gives infinite upper left density since the quotient grows at least as a positive power of \(Y_{n+1}\). At the boundary \(A=2\), the power test alone is inconclusive, but the exact recursion gives
\[
       \frac{Y_{n+1}}{\prod_{j\le n}Y_j}=Y_1 B^n,\qquad
       \log Y_{n+1}\asymp 2^n .
\]
Since \(\varphi(d_n)\le \varphi(d_0)2^n\prod_{j\le n}Y_j\), the left difference quotient is bounded below by a constant times \((B/4)^n\), which diverges. The large constant also keeps separation valid at this endpoint.

For any finite Borel measure, the set where the lower local dimension is at most \(a\) has Hausdorff dimension at most \(a\): for any \(s>a\), arbitrarily small witness balls have mass at least \(r^{s'}\) with \(a<s'<s\); a disjoint-ball covering bounds their \(s\)-cost by a constant times the maximum radius to \(s-s'\). Thus every set where the lower local dimension is below \(1/(A-1)\) is null for the Cantor probability, by its Frostman bounds and a countable union over rational thresholds. The exact level \(1/(A-1)\), with infinite upper left density, consequently has dimension at least \(1/(A-1)\) in each \(J\), and the universal bound gives equality. Vary \(A\in[2,\infty)\). For \(\alpha=0\), fixed finite addresses give lower local dimension zero and infinite upper *right* density immediately by the packet bound. To obtain the stated left-sided version at \(\alpha=0\), use the same infinite-address construction with \(Y_{j+1}=B Y_j^{j+2}\): the packet remains to the left, and its log-mass divided by \(\log Y_{j+1}\) tends to zero. The universal upper bound then gives dimension zero.
