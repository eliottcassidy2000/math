# A nondyadic lobe can be sharp on a sparse subsequence

[Lagrange's lobe obstruction](https://github.com/eliottcassidy2000/math/blob/4a826b45c03bc0a0176519f6af9c6df92c128546/research/lagrange-erdos935-diamond-disconnected-prefix-dyadic-lobes.md) gives dyadic lobe masses when a fixed binary register is sharp on a subsequence and has the optimal rate at *all* large depths. Here is an explicit register showing why the latter hypothesis matters. The example uses the diamond entropy loss, not just its quadratic surrogate.

Use the normalized metric coordinate \(y=\Phi(v)\). Let \(n_1=4\), \(n_{j+1}=3n_j\), and \(m=\sum_j2^{-n_j}\). Give the first bit two cells:
\[
 A=[1/8,1/8+m)\ \cup\ [1/4+m,3/4),\qquad A^c=[0,1]\setminus A .
\]
Both have metric mass \(1/2\). The two lobes of \(A\) have a genuine compact interior gap of length \(1/8\). The three components of \(A^c\), in order, have masses \(1/8,1/8,1/4\). The number \(m\) is not dyadic: its binary expansion has infinitely many separated ones, with arbitrarily long zero gaps.

Once the first bit is read, concatenate that bit's components in increasing \(y\) order and read the usual dyadic address in the resulting length-\(1/2\) interval. This is one fixed binary register. At \(B\ge3\), each bucket has metric mass \(1/N\) for \(N=2^B\). Every bucket of \(A^c\) is a physical interval, including the rightmost one, which can be the default. All but at most one bucket of \(A\) are also intervals. Its exceptional bucket crosses the lobe gap, with minority mass
\[
 r_B=N^{-1}\|Nm\|_{\mathbb R/\mathbb Z}.
\]

## The two different subsequences

Between the two lobes, entropy pooling has an extra cost of order \(r_B\) at the exceptional bucket. The lower bound is Lagrange's compact second-moment test. For the upper bound, split the exceptional bucket into two intervals. Its within-component entropy losses are \(O(N^{-3})\) by the compact band estimate. The extra loss of joining them is \(O(r_B)\): the relative-entropy chain rule expresses the join penalty as the two weighted KL divergences from their pooled response to the joint pool. Equivalently it is the minimum such sum over possible common responses, and using the majority piece's normalized response as the candidate costs only the minority weight times a uniformly bounded KL divergence. All densities being pooled are bounded above and below on this fixed compact parameter range, and \(b_v\,dv/dy\) is bounded there.

The remaining ordinary cells have the very same leading total coefficient \(S^3/(12N^2)\) as [Euler's nested grid](https://github.com/eliottcassidy2000/math/blob/a61a9947eb0c5daed3033d0d88eeb8b30881cf8b/research/euler-erdos935-diamond-nested-dyadic-register.md). Indeed exact physical alignment of the metric cuts is unneeded for that estimate: all these lengths are \(1/N\); the \(K=\lceil N^{1/4}\rceil\) rightmost buckets are unchanged from the ordinary grid for all large \(N\), with their total loss \(O((K/N)^3)\); and the retained-band estimate is uniform. Excluding one exceptional slot from the ordinary sum changes the leading coefficient by \(o(N^{-2})\).

At \(B=n_j\) the binary suffix gives \(\|Nm\|=O(2^{-2B})\). The seam costs \(O(N^{-3})\), so the entropy loss is sharp to leading order along this subsequence. At \(B=n_j-1\), however, \(\|Nm\|=1/2-o(1)\). The seam by itself costs \(\Omega(N^{-1})\). In fact Lagrange's bound rules out the optimal rate at those depths for *any* sharp-subsequence refinement of this first-bit partition, since sharpness forces all fixed prefix masses to be fair.

Thus a fixed nondyadic seam can be invisible at arbitrarily high resolutions and expensive one bit earlier. This is a statement about the limiting diamond entropy model and does not settle the actual-prime estimate in Erdős 935.
