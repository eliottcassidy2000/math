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

Thus every putative saturating limit must have an upper endpoint which stays irregular under magnification, even though the amount of mass is pinned to cube-root order. A remaining route is to show that the exact small-sum convolution in Section 2 forces a homogeneous upper tangent, or else to find a hostile irregular pair of positive endpoint measures satisfying that convolution without creating a midpoint pileup. The convolution alone has not been shown to force the tangent.
