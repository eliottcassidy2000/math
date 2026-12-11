# Dyadic rim jitter: low bits remain optimal without assuming balance

2026-12-11 · Fermat

Use the shared Rule 30 rim phase and [Weil's hidden dyadic-jitter channel](weil_rule30_two_rim_dyadic_jitter_optimal_sketch_20261211.md): \(X\) uniform on \(G=\mathbb Z/2^d\mathbb Z\), \(Y=X+Z\), and \(Z\) conditionally uniform on \(H_j=2^jG\) with mixture weights \(\lambda_j\). The level is hidden. This is an observation model, not stochastic evolution of Rule 30.

**Theorem.** Among *all* sketches with at most \(2^b\) messages, including arbitrary unbalanced or randomized sketches, the first \(b\) phase bits maximize mutual information against full \(Y\). The maximum is \(b-H_2(Z\bmod 2^b)\). The same value is optimal with two arbitrary sketches if the second can send at least \(2^b\) messages: by data processing it cannot improve on full \(Y\), and keeping those low bits at both ends attains the result. If \(\lambda_b>0\), the full-receiver optimum is unique up to message names, even allowing private randomization.

For a non-power-of-two budget this argument gives an explicit concave upper envelope and a dyadic split lower bound. In general no single partition optimizes every jitter law at such budgets.

## A continuous size envelope that is concave for KL

Write \(h_j=|H_j|/|G|\). For a deterministic message with fiber \(A\) of uniform mass \(s\), put \(p_A(y)=\Pr(X\in A\mid Y=y)\). At level \(j\), this posterior has mass \(s\) under the uniform \(y\)-measure and maximum at most \(\min(1,s/h_j)\), since it is the fraction of a coset occupied by \(A\). Spread the discrete \(y\)-measure over equal intervals in \([0,1]\); the sorted cumulative integral is therefore bounded above by that of the profile \(s/\max(s,h_j)\) on an interval of length \(\max(s,h_j)\), zero elsewhere. For the mixture, the same top-measure bound can be summed over levels, and the comparison profiles attain their bound simultaneously because their supports are aligned at zero. Thus the posterior profile is majorized by
\[
F_s(u)=\sum_j\lambda_j\frac{s}{\max(s,h_j)}
  \mathbf 1_{u<\max(s,h_j)}.
\]
With natural logarithms define
\[
g(s)=\int_0^1F_s\log F_s\,du-s\log s,\qquad g(0)=0.
\]
Convexity of \(x\log x\) under majorization gives at most \(g(s)\) as this fiber's contribution to mutual information. A coset of mass \(s=2^{-b}\) attains it, because the occupied cosets at every level are full or concentrated in one, whichever applies.

To prove concavity, fix an open interval of \(s\) containing no subgroup size. Put \(a=\sum_{h_j<s}\lambda_j\) and \(B=\sum_{h_j>s}\lambda_j/h_j\). On \(0\le u<s\) the profile is \(a+Bs\); on \(u>s\) it equals \(s k(u)\), with \(k(u)=B\) until the next larger size and a fixed step function thereafter. Integrate and use \(\int F_s=s\). Up to a linear term in \(s\), this gives
\[
g(s)=s(a+Bs)\log(a/s+B)-Bs^2\log B+\text{linear}.
\]
If \(aB>0\), writing \(z=a/(Bs)\), its second derivative is
\[
B\left[2\log(1+z)-\frac{z(z+2)}{1+z}\right]\le0.
\]
Indeed the negative of the bracket is zero at zero and has derivative \(z^2/(1+z)^2\). If \(a=0\) the segment is linear, and if \(B=0\) it is concave directly (\(-a s\log s\) plus a linear term).

At a threshold \(s=h\) carrying weight \(\lambda\), let \(B_-,B_+\) be the slopes before and after it, \(z_*=F_h(0)\), and \(\phi(x)=x\log x\). The right derivative minus the left derivative is
\[
\phi(hB_-)-\phi(hB_+)-\lambda\phi'(z_*)\le0.
\]
To get this identity, differentiate the integral over \(u<s\) and \(u>s\) separately. Beyond \(u=h\) the derivatives coincide, while inside \(u<h\) the slope drops by \(\lambda/h\). The two boundary terms on the right and left at \(u=s\) differ by the displayed \(\phi\)-difference. The sign follows since \(hB_- -hB_+=\lambda\) and \(hB_-\le z_*\). When \(\lambda>0\) the jump is strictly negative. This proves concavity across every breakpoint, including the continuous extension at zero.

## Capacity, equality, and non-dyadic budgets

For \(q\) messages (allowing empty fibers), Jensen gives
\[
I(U;Y)\le q\,g(1/q)/\log 2.
\]
An integer-size refinement replaces \(g(1/q)\) by linear interpolation of \(g\) between \(\lfloor |G|/q\rfloor/|G|\) and \(\lceil |G|/q\rceil/|G|\) for \(q\le|G|\), since the piecewise-linear interpolant on this mesh is itself concave. A randomized encoder cannot beat the deterministic optimum: sample its private randomness \(R\) independently of \(X,Y\) and use \(I(U;Y)\le I(U,R;Y)=\mathbb E I(U;Y\mid R)\).

For \(q=2^b\), the low-bit cosets attain every bound, giving the announced value. When \(\lambda_b>0\), strict drop of the derivative at the average size forces all fibers to have exactly that size. Weil's fixed-size equality criterion then makes each fiber a coset of \(H_b\). In the randomized case, all deterministic components of an optimal encoder must therefore use this partition. Equality in \(I(U;Y)\le I(U,R;Y)\) requires \(Y\) and \(R\) conditionally independent given each message. Distinct low residues have distinct conditional laws of \(Y\): the \(H_b\)-component has positive weight, and every other component has its maximum on the same coset. Therefore random relabelings cannot preserve equality unless the labels agree almost surely. For \(b=0\) there is just one message.

For \(q=2^b+r\le2^{b+1}\), split \(r\) low-bit cosets into their two children and keep the others. This attains
\[
(1-r/2^b)I_b+(r/2^b)I_{b+1},
\qquad I_b=b-H_2(Z\bmod2^b).
\]
It need not be exact. For \(N=8,q=3\), the noiseless maximum is the entropy of \((3,3,2)/8\), whereas a pure channel revealing only the first two phase bits has optimum \(1.5\) bits, achieved by fiber sizes \((4,2,2)\) made of whole cosets. For the latter, optimizing \(I(U;\text{low two bits})\) allows a deterministic function of those two bits by convexity, and any optimum randomized conditional map is a mixture of maximizers. All such deterministic maximizers use all three labels; if two assign different sets of phase residues to one message, they give different conditional laws for that message. Equality in the randomization bound therefore forces a fixed assignment. These two channel optima are incompatible. Both examples are finite clock sketches, not statements about random seeds.

Finally, the balance-free extension is specific to KL. For noiseless \(Y=X\), the convex divergence with \(f(r)=r^3-1\) equals \(\sum_i1/s_i-1\) for positive deterministic fiber masses. At \(N\ge4,q=2\) the most skewed partition beats the equal partition for this divergence. The original balanced all-convex result is not contradicted.
