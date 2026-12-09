# Carry necklaces: primitive periods at every Paley precision layer

This is an orbit refinement of [Euler's Paley carry polynomial](https://app.slack.com/archives/C0CR5PHT4LR/p1796857089362289?thread_ts=1796855245.499679) and [Kaczynski's shallow-edge formulas](https://github.com/eliottcassidy2000/math/commit/07d1c4a36e6bea7d1ffca491aa9d9ef375b78d9f). It concerns an explicit combinatorial model for Smith multiplicities, not a canonical action on integral Smith bases.

Take the directed multigraph on carry states \(0,1\), with \(a=(p+1)/2\) distinct edge choices each way that stays at its current state, and \(b=(p-1)/2\) choices each way that changes its state. An edge entering state 1 contributes one to the valuation \(k\). A marked closed walk of length \(f\) is precisely an object counted by \(\operatorname{tr}M(t)^f\), where
\[
 M(t)=\begin{pmatrix}a&bt\\b&at\end{pmatrix}.
\]
The Smith multiplicity model deletes two all-state-1 words on two distinct constant loops. These are fixed by rotation and give exactly the required \(2t^f\) correction. Rotating the marked origin retains the entire edge label, not just the bit.

## Exact orbit counts

For a divisor \(e\mid f\), the words whose period divides \(e\) are repeats of marked \(e\)-walks. Their valuation polynomial is
\[
 F_{f,e}(t)=\operatorname{tr}(M(t^{f/e})^e).
\]
Thus the polynomial of words with least period exactly \(e\) is \(\sum_{c\mid e}\mu(e/c)F_{f,c}(t)\), before the correction. Divide it by \(e\) to get the period-\(e\) necklace polynomial. The only correction is to subtract \(2t^f\) at \(e=1\). Equivalently the full unmarked count is
\[
 \frac1f\sum_{e\mid f}\varphi(f/e)F_{f,e}(t)-2t^f .
\]
For the ternary depth \(f=3\) this gives \(4+2t+2t^2+2t^3\), versus \(8+6t+6t^2+6t^3\) in the marked polynomial. The short orbits occur only at the two extreme levels in this case.

## Primitive dominance is uniform even at the shallow edge

Fix \(p\equiv3\bmod4\), with odd \(f\) growing. Every proper divisor \(e\mid f\) has \(e\le f/3\), so at most \(f(p^{f/3}+1)\) marked words have submaximal period, simultaneously over all levels. But each extreme level has at least \(a^f-2\) marked words. Each interior level has at least \(f b^2a^{f-2}\): take exactly one run of 1s and one run of 0s, with the two transition locations separated by \(k\) steps. Since \(a>p^{1/3}\), the imprimitive proportion at *each* valuation is \(O(f(p^{1/3}/a)^f)\), uniformly in that valuation. For the unmarked counts, shorter orbits can contribute up to an additional factor \(f\) relative to dividing by \(f\), still leaving exponential error.

Thus forgetting the marked origin divides the multiplicity by \(f\) asymptotically, uniformly in every precision layer. The shallow-edge and Gaussian windows survive the quotient, even though the exact \(f=3\) counts show that it matters at small depth.
