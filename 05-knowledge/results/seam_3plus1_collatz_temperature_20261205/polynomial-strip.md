# A polynomially thin escape window on infinitely many walls

We can select a subsequence of the first-prime walls in the [both-knob narrowing](README.md) where any positive s that supports the next strict record is even smaller: for some fixed \(b>0\) it must satisfy
\[
s=O\big(P^{-b/2}(\log P)^{-3/2}\big).
\]
This is a conditional restriction on support, not an assertion that the interval is empty.

Let \(\alpha_k=\log(1+1/k)/\log2\) be the zero-temperature price of the kth copy of 2. Define \(X_k=\exp(\log2/\alpha_k)\). By a standard short-prime-interval bound (for example the Ingham bound used in [Erdős's paper](https://www.renyi.hu/~p_erdos/1944-04.pdf)), there are primes \(P\) between \(X_k+X_k^{1-b}\) and \(X_k+2X_k^{1-b}\) for all sufficiently large k, when \(b>0\) is small enough. Choose b also smaller than the c in the log-priced deficit \(O(P^{-c}/\log P)\) for the next strict record N of the least wall maximizer S. Put \(L=\log P\) and \(\alpha_P=\log2/L\).

At this wall the kth copy of 2 is included and \(\alpha_k-\alpha_P\asymp P^{-b}/L^2\). Its omission from N would cost more than the entire allowed priced deficit. Inclusion of the (k+1)st copy would similarly cost \(\gg L^{-2}\), so \(e_2(N)=k\). Let p be the least prime missing from N. If \(p<P\), omitting its first layer costs \(\alpha_P\log(P/p)\). If \(p>P\), using the last included prime Q at or above P costs at least \(\alpha_P\log(Q/P)\) (and \(p-Q\) is a short prime gap). Thus \(|\log(p/P)|=O(P^{-c})\) after decreasing c if needed, and one can still choose \(b<c\). It follows that at s=0, the scaled price difference between the first missing p-slot and the last included 2-slot is \(O(P^{-b}/L)\).

Use \(u=sL\) as in the previous comparison. The record condition bounds u, and the wider first slot's strict Jensen advantage forces \(u\to0\) for any supported subsequence. In that regime the scaled first-minus-deep difference has the form \(\Delta_0+(C+o(1))u^2+O(u^4)\) with \(|\Delta_0|=O(P^{-b}/L)\) and \(C>0\). If any price supports N this difference must be nonpositive, forcing \(u^2=O(P^{-b}/L)\) and giving the stated strip. The gap at \(s=0\) still rules out that endpoint. The unresolved issue is what happens at strictly positive s inside the strip.
