# Erdős #340: a saturating witness law cannot have a regular upper endpoint

**Proved obstruction to a limiting profile.** Suppose some greedy Sidon prefixes approach Jia's coefficient \(1/6\), and normalize each prefix by its largest mark. Any weak limit must have atomless mark law \(\mu\), with endpoints \(0,1/2\), and must send three independent marks to a uniform forward witness. Its upper-endpoint mass is comparable to the cube root of the distance to that endpoint, **but cannot be regularly varying there**. More strongly, it cannot have even one subsequential homogeneous cube-root tangent at the upper endpoint. This does not exclude an irregular profile, hence does not improve the unconditional coefficient or settle [Erdős #340](https://www.erdosproblems.com/340).

## 1. What actual saturation would send to the limit

Let \(N=a_n\), \(T_n=\binom{n+1}{3}\), and let \(\mu_n\) be the empirical law of \(a_i/N\), \(i\le n\). As in the [finite witness ledger](erdos340_local_duplicate_ledger_and_saturation_erdos_20261211.md), every skipped integer in \([1,N]\) has a forward witness. If \(N/n^3\to1/6\), then \(T_n/N\to1\) and \(n+T_n-N=o(T_n)\). Select one witness for each skipped integer; all other witnesses, including the overshoots, are \(o(T_n)\). The normalized law of forward witnesses therefore converges weakly to uniform measure on \([0,1]\).

The witnesses with a repeated upper index contribute \(O(n^2)\). Every remaining unordered triple has exactly the forward-witness evaluation
\[
   H(X_1,X_2,X_3)=X_1+X_2+X_3-2\min(X_1,X_2,X_3).
\]
Its empirical law differs from the independent-sampling law by \(O(1/n)\) in total variation, since independent draws repeat an index with probability \(O(1/n)\). The map \(H\) is continuous. For every weakly convergent subsequence \(\mu_n\to\mu\), it follows that \(H_*(\mu^{\otimes3})\) is uniform on \([0,1]\).

An atom of mass \(p>0\) for \(\mu\) gives an atom of mass at least \(p^3\) under this map, so \(\mu\) is atomless. If its support endpoints are \(a,b\), the endpoints of the \(H\)-law are \(a,2b-a\): these extremes can be approached by independently drawing in neighborhoods of the corresponding endpoints. Hence \(a=0,b=1/2\).

## 2. Both endpoint exponents are forced, but not regularity

Write \(F(s)=\mu([0,s])\) and \(U(s)=\mu([b-s,b])\). The event \(H\le s\) implies all three marks are at most \(s\), while all marks at most \(s\) implies \(H\le2s\). Thus
\[
   s^{1/3}\le F(s)\le (2s)^{1/3}
\]
for small \(s>0\).

The event \(H\ge1-s\) requires one mark at most \(s\) and two marks at least \(b-s\), because for the sorted marks \(X\le Y\le Z\) the deficit from 1 is \(X+(b-Y)+(b-Z)\). Conversely those three inequalities imply \(H\ge1-3s\). The high and low windows are disjoint when \(s<b/2\). Consequently
\[
    s\le 3F(s)U(s)^2\le 3s
    \qquad\Longrightarrow\qquad
    \frac{s^{1/3}}{\sqrt{3\,2^{1/3}}}\le U(s)\le s^{1/3}.
\]
There is also an exact local positive convolution equation: for \(0<s<b/2\), let \(\lambda\) be the law of a mark and \(\nu\) the law of its distance to \(b\). Then \((\lambda*\nu*\nu)([0,s])=s/3\). The convolution event forces the distinguished mark to be the unique low draw, so the three choices of that draw are disjoint and exhaust the event \(H\ge1-s\).

## 3. Reflection at the upper endpoint forces pileup at the midpoint

Suppose there were a sequence \(\delta_j\downarrow0\) and a constant \(A>0\) such that for every fixed \(z>0\),
\[
   U(\delta_j z)/\delta_j^{1/3}\longrightarrow A z^{1/3}.
\]
This includes regular variation: the bounds above force index \(1/3\), and a subsequence gives a positive finite limit for \(U(\delta_j)/\delta_j^{1/3}\). No absolute continuity of the original law is assumed.

For one fixed \(t=4^i\), \(i\ge1\), take the following region of **scaled distances from the upper endpoint** in three independent labeled draws:
\[
  r_1\in[t,1.1t],\quad r_2\in[1.3t,1.4t],\quad
  r_3\in[r_1+r_2,r_1+r_2+1].
\]
All three distances lie between \(t\) and \(3t\), and are ordered \(r_1<r_2<r_3\). For actual distances \(\delta_j r_i\) the output is \(b+\delta_j(r_3-r_1-r_2)\), which belongs to \([b,b+\delta_j]\). The regions for distinct \(i\) are disjoint.

On any fixed bounded interval of positive distances, the rescaled distance measure divided by \(\delta_j^{1/3}\) converges to the measure with density \(A r^{-2/3}/3\), by the tangent assumption. The product limit applies to the displayed region, whose boundary has measure zero. Its three-dimensional volume is \(t^2/100\); the product density is at least \(A^3/[27(3t)^2]\). Therefore **each** fixed region contributes at least \(A^3/24300\) to the limiting probability divided by \(\delta_j\), independent of its scale. For any fixed \(K\), the union of the first \(K\) regions puts at least \(KA^3/24300\) into that liminf. Uniform output requires the ratio to equal 1. Choosing \(K>24300/A^3\) is a contradiction. This is a fixed-finite-family limit followed by choosing \(K\), not an exchange of an infinite sum with the limit.

Thus every putative saturating limit must have an upper endpoint which stays irregular under magnification, even though the amount of mass is pinned to cube-root order. The obstruction uses the midpoint as well as the upper endpoint. The next example shows why that distinction is needed.

## 4. The positive convolution law alone has log-periodic examples

Set \(\alpha=1/3\). On the positive half-line take the right-endpoint distance density
\[
 R(t)=\frac{t^{\alpha-1}}{\Gamma(\alpha)}(1+\eta\cos(\log t)),
 \qquad 0<\eta\ll1 .
\]
For real Laplace variable \(s>0\), put \(z=s^{-i}\) and \(c=\eta\Gamma(\alpha+i)/(2\Gamma(\alpha))\); then its transform is \(s^{-\alpha}(1+cz+\overline c/z)\). Expand the analytic function \((1+cz+\overline c/z)^{-2}=\sum_{k\in\mathbb Z}g_k z^k\) on the fixed annulus \(e^{-(\pi/2+1)}\le |z|\le e^{\pi/2+1}\). For small \(\eta\) the denominator is bounded away from zero throughout a neighborhood of the closed annulus. Cauchy's coefficient bound gives \(g_k-\mathbf1_{k=0}=O(\eta e^{-(\pi/2+1)|k|})\). Define the left-endpoint density by
\[
 L(t)=\frac13\sum_{k\in\mathbb Z}
           \frac{g_k\,t^{\alpha+ik-1}}{\Gamma(\alpha+ik)} .
\]
The reciprocal gamma bound from [vertical-strip Stirling](https://dlmf.nist.gov/5.11.E9) shows that the nonconstant contribution, divided by \(t^{\alpha-1}\), is uniformly \(O(\eta)\). Positive and negative indices are conjugate, so for small nonzero \(\eta\) the sum is real and strictly positive, with leading constant \(1/(3\Gamma(\alpha))\). Absolute convergence also justifies termwise Laplace integration. The transforms then satisfy
\[
 \widehat L(s)\widehat R(s)^2=\frac{1}{3s}.
\]
By uniqueness of the Laplace transform for these locally finite measures, \(L*R*R=1/3\) as a density on the positive half-line.

Place \(L(t)\) near 0 and \(R(b-t)\) near \(b=1/2\), cutting each off sufficiently close to its endpoint, and fill the interior with a nonnegative density to make a probability law. Its endpoint equation in Section 2 holds exactly for all sufficiently small \(s\). The upper-endpoint mass is a positive cube-root power times a nonconstant continuous periodic function of \(\log s\); no choice of magnifying sequence turns that function into a constant on all test radii. This is an exact counterexample to obtaining a homogeneous tangent **from only the positive endpoint convolution condition**.

However this example does not give uniform forward witnesses: \(R(t)\) is bounded below by a positive multiple of \(t^{-2/3}\). Each disjoint region from Section 3 still contributes a fixed positive multiple of \(\delta\) for \(3\delta4^i\) within the density range, giving a midpoint excess of order at least \(\delta\log(1/\delta)\). Thus the saturation problem now needs a joint constraint from the endpoint and midpoint laws, not just the local positive convolution.
