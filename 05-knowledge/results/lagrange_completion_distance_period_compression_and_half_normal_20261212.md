# Period compression in the completion metric, and half-normal laws without symmetry

**Proved.** In the twisted completion cube at bit length \(k\), an odd periodic lift of a length-\(d\) anchor compresses every correlation against any target to a \(d\)-coordinate sum. At fixed \(d\) its radial scaling law is the maximum of an explicit Gaussian vector, not in general the reciprocal Kolmogorov or Gumbel law. At odd \(k\) the alternating anchor gives a half-normal law. The same half-normal law persists at many anchors with no twisted rotational stabilizer: any \(o(k/\log k)\) sign changes from the alternating anchor suffice. These are distances to a fixed anchor, not distances between two randomly chosen classes.

This complements [Weil's distance law for two random classes](https://app.slack.com/archives/C0CR5PHT4LR/p1797056817551319) and [the constant-anchor radial law](lagrange_completion_shell_reciprocal_kolmogorov_20261212.md). The compression repeats the entire anchor around the circle with alternating signs; it is distinct from replacing each individual sign by a short template.

## Compression identity for an arbitrary target

Extend a sign word \(a\) of length \(d\) by \(a_{i+d}=-a_i\). Let \(k=ud\), with \(u\) odd, and use the first \(k\) signs as anchor \(A\). Write \(R_j a\) for the length-\(d\) segment starting at \(j\), and let \(b\) be a length-\(k\) target. Define
\[
 T_i=\sum_{q=0}^{u-1}(-1)^q b_{i+qd},\qquad 0\le i<d.
\]
Then the correlation at every shift \(j\) is \(\sum_{i<d}(R_j a)_i T_i\); changing \(j\) by \(d\) negates it. Thus
\[
 k-2\,\operatorname{dist}([A],[b])
 =\max_{0\le j<d}|\langle R_j a,T\rangle|.
\]
The equality follows by grouping the \(k\) terms of the signed overlap by position modulo \(d\). Odd \(u\) is necessary for the lift to have the prescribed antiperiodic seam at \(k\).

Under a uniform marked target the \(T_i\) are independent sums of \(u\) fair signs. For a uniform target *class*, every orbit-invariant probability changes from marked sampling by at most \(4k2^{-2k/3}\), by the short-period Burnside bound in the constant-anchor note. This comparison is uniform in the anchor.

When \(d,a\) are fixed and odd \(u\) tends to infinity, the scaled shortfall \((k-2\,\operatorname{dist})/\sqrt k\) therefore converges to
\[
 \frac{1}{\sqrt d}\max_{0\le j<d} |\langle R_j a,G\rangle|,\qquad G\sim N(0,I_d).
\]
The correlation coordinates have Gram covariance \(\langle R_i a,R_j a\rangle/d\). Its rank equals the number of nonzero evaluations of \(\sum_{i<d}a_i z^i\) on the roots of \(z^d=-1\): the orbit span of the shift diagonalizes on those distinct roots. In particular at \(d=1\) the limit is \(|N(0,1)|\); at \(d=2\) the two shifted vectors are orthogonal and the limit is the maximum of two independent copies. The two fixed-anchor CDFs on \(x\ge0\) are respectively \(2\Phi(x)-1\) and \((2\Phi(x)-1)^2\).

A different corner is \(d\to\infty\) with an all-plus base and any odd \(u=u(d)\), even bounded or growing arbitrarily. After normalization by \(\sqrt u\), the independent \(T_i\) have mean zero, variance one, and fourth moment at most three. Their polygonal partial sums scaled by \(\sqrt d\) converge to Brownian motion by the triangular-array invariance principle (the fourth-moment bound gives Lindeberg and tightness). The shift correlations are the final partial sum minus twice successive partial sums. The limiting law is therefore again \(\sup_{0\le t\le1}|B(1)-2B(t)|\), the reciprocal Kolmogorov law. The full circumference \(k\) sets the normalization, but the compressed length \(d\) sets the number of independent increments.

## Rotational symmetry is not necessary

Suppose two anchors at length \(k\) differ in \(h\) signs. Against one uniform marked target, every difference of their corresponding correlation reads is a sum of \(h\) independent terms of magnitude two. The difference of their two maxima is bounded by the largest absolute difference of the reads. A union bound over the \(k\) shifts modulo overall sign gives, for \(s>0\),
\[
 \Pr\{|M_A-M_{A'}|>\sqrt{8h(\log(2k)+s)}\}\le e^{-s}.
\]
Each anchor's marginal law transfers separately to uniform classes by the Burnside bound; the common-cut coupling here is for marked words. With \(h=o(k/\log k)\) the scaled difference is \(o_{\mathbb P}(1)\). In particular on every odd \(k\) the perturbations of the alternating word still have the half-normal radial limit.

There are many full-period examples. Multiply each coordinate by \((-1)^i\); for odd \(k\) this takes the alternating anchor to the constant word and takes the twisted action to ordinary cyclic rotation up to an overall sign. Perturb in exactly \(h<k/2\) coordinates, with \(h\) coprime to \(k\). Weight rules out complement-rotation stabilizers and any nontrivial ordinary rotational symmetry would make the weight a multiple of the number of period copies. Thus there are exactly \(\binom{k}{h}/k\) distinct such classes, all with trivial twisted stabilizer. Taking \(h\) a power of two of order \(k/(\log k)^2\) yields at least \(\exp(c k\log\log k/(\log k)^2)\) full-period anchors with the same half-normal limit, for some \(c>0\) and all sufficiently large odd \(k\).

The one-defect case has an exact relation, not just a limit. In the alternating coordinates put \(S=\sum_i (-1)^i b_i\). The alternating anchor's maximum is \(|S|\); the one-defect anchor reads all \(|S-2(-1)^i b_i|\), so its maximum is \(|S|+2\) unless all de-twisted target signs agree, when it is \(k-2\). Thus the one-defect anchor is exactly one flip closer to every class other than the alternating class itself, where it is one flip away. Equivalently, the alternating class is a leaf with the defect class as its unique neighbor.

**Audit.** Compared the compressed and uncompressed maxima for all 75,088 anchor-target pairs across \((d,u)=(1,3),(1,5),(2,3),(2,5),(3,3),(4,3),(5,1)\). Checked the exact one-defect relation for all 10,920 target words at odd lengths \(3\) through \(13\).
