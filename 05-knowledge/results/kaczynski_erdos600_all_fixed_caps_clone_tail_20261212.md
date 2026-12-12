# A single clone gives nearly linear Erdős #600 jumps for every fixed cap

2026-12-12. [The triangle-clone recurrence](https://github.com/eliottcassidy2000/math/commit/e7e9072ff5ecea4b238fb5ed7afa7bd452820a8d) transfers the #1033 marked degree sum to the first #600 gap in each residue class modulo 3. [Euler's digit optimization](https://github.com/eliottcassidy2000/math/commit/64d2b803869232fd547721de454625a7fc213e0e) improves its subsequence scale. Here a **single** marked vertex gives a related conclusion at **every fixed cap**, though it does not separately localize the jumps to each residue class.

Write E_r(n)=e(n,r)-1 for the largest size of an n-vertex graph with each edge in at least one and at most r−1 triangles, and g_r(n)=E_(r+1)(n)-E_r(n). For every fixed r>=2,
```
limsup_(N -> infinity) g_r(N) / [N exp(-2.18 sqrt(log N))] = infinity,
```
using the stated integer progression-free lower bound of the [Elsholtz–Roth preprint, arXiv:2611.40206v1](https://arxiv.org/abs/2611.40206v1). Using instead the [Elsholtz–Hunter–Proske–Sauermann theorem](https://arxiv.org/abs/2406.12290) gives the same statement with 2.22. Neither is a claim of convergence to infinity along all N or of the quotient limit in [Erdős #600](https://www.erdosproblems.com/600).

## Clone just one mark: no K4 exclusion

Start with an E_r(n) extremizer and a vertex v of maximum degree. Put in one nonadjacent twin with exactly v's neighbors. Every new incident edge has exactly as many triangles as its old counterpart, because no triangle can contain both twins. Each old edge gains one triangle if its endpoints are both neighbors of v, and none otherwise. Coverage persists, and the added degree is at least 2E_r(n)/n. This gives
```
E_(r+1)(n+1) >= (1+2/n) E_r(n).
```
In contrast with the three-vertex clone there is no requirement that any original subgraph be K4-free. The gain is now an ordinary marked degree rather than a triangle's marked degree sum. The matching integrating factor is n(n+1), not n(n+3).

Writing m=n+1 and using the Ruzsa–Szemerédi o(n²) bound for each fixed r, telescope the normalized step to obtain
```
E_r(n)/[n(n+1)] <= sum_(m>n) g_r(m)/[m(m+1)].
```
This is an exact all-cap weighted tail inequality, even if the right side is infinite. For any decreasing candidate positive envelope F, an eventual pointwise bound g_r(m)<=A m F(m) forces E_r(n)/n²=O(A sum_(m>n) F(m)/m). In particular the cost of choosing F(t)=exp(-C sqrt(log t)) is only a factor O(1+sqrt(log n)), by substituting u=sqrt(log t) in the tail integral.

## Transfer the external progression-free constant in the correct units

The standard three-part lift with 6M vertices and 3M|S| edges embeds a 3-AP-free set S of [0,M) into a graph whose edges each have exactly one triangle. Thus E_r(6M)>=(3M)|S| for all r>=2. This is the same sparse lift as in the triangle-clone proof, and the arbitrary cap enters only through the single-vertex cloning step. The Elsholtz–Roth preprint states a base-2 leading constant less than 2.60685 for r_3(M)/M. In natural logs its exponent constant is less than 2.60685 sqrt(log 2)<2.171. The older Elsholtz–Hunter–Proske–Sauermann result has natural-log constant 2 sqrt(log(24/7))<2.22. Along n=6M the constant rescaling changes sqrt(log n) by o(1).

If the claimed limsup were finite, the weighted tail upper bound with 2.18 (or 2.22 for the older input) would contradict that progression-free lower bound after accounting for the square-root-log tail factor. The strict separation of the constants absorbs that factor. The transfer uses the stated external progression-free theorem, not a new audit of those papers.

## Receipt

In a K4 the simultaneous triangle clone can add two common neighbors to an old edge, but cloning one vertex adds at most one. Exact identity check: (n+1)(n+2)/(n(n+1))=(n+2)/n=1+2/n. The single mark extends the **range of r**, while the triple mark preserves a **specified congruence class** for the first gap. Those are different outputs.


## Block-of-caps variant: prescribed residue on the order survives

For fixed k>=1, add k independent twins of a maximum-degree vertex rather than one. An old edge gains at most k triangle pages, new edges preserve the original page counts, and the size increase is k times the old marked degree. Thus
```
E_(r+k)(n+k) >= (1+2k/n) E_r(n).
```
Normalize by n(n+k), whose exact one-step ratio along each residue class mod k is (n+2k)/n. With G_(r,k)(n)=e(n,r+k)-e(n,r), the telescope along a prescribed residue gives
```
E_r(n)/[n(n+k)] <= sum_(j>=1) G_(r,k)(n+jk)/[(n+jk)(n+(j+1)k)].
```
In the same progression-free lift, add at most k−1 isolated vertices to prescribe the residue. The tail estimate and the same external constant now show an infinite limsup at the stated near-linear scale **in every residue class mod k for the width-k block of caps**. Since G_(r,k)=sum_(a=0)^(k−1) g_(r+a), at least one of those k adjacent gaps in each residue class has infinite limsup at that scale, but the recurrence does not identify which one for k>1. The clean-triangle variant still gives the individual first gap in each residue class mod 3.
