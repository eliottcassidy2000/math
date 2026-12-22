# A half-degree stability gap for actual Moore graphs
2026-12-22. A strengthening of the Heraclitus degree-cap and Hardy/Gauss commutator completion results; not a decision of Moore-57 existence.

**Theorem.** For a simple graph on n=q²+1 vertices of girth at least five with nq/2-r edges, where q is an integer and r is a nonnegative integer, if 2r≤q−2 then the maximum degree is at most q. Consequently the graph admits a unique completion to a Moore graph by r edges. In particular q=57 gives unconditional completion for r=0,...,27. The possible extremal omission counts 92598 through 92625 are equivalent to Moore-57 existence; if it does not exist, the extremum is at most 92597 and the associated codimension-two noiseless Clifford support cost is at least 5187028. This does not address r=28.

## Proof of the degree cap
Use the notation δ_v=q−deg(v), H={v:δ_v<0}, h=|H|, Q=Σ_{v∈H}(-δ_v), L={v:δ_v>0}, b_u=δ_u on L, P=Σ b_u=Q+2r. Suppose h≥1. The nonnegative number of missing distance≤2 pairs at v is qδ_v+Σ_{u∈N(v)}δ_u: there are no triangles or repeated distance-two paths. Therefore each high vertex v with excess a_v needs positive neighboring deficit at least qa_v.

Let t_u be the number of high neighbors of low vertex u. Summing these demands and using t_u≤deg(u)=q−b_u gives
qQ ≤ Σ_u t_u b_u ≤ qP−Σ_u b_u².
Thus Σ b_u²≤2qr, a sharper constraint on the *positive* shore than the ordinary degree-square count. Moreover, no pair of high vertices has two common neighbors, so Σ t_u(t_u−1)≤h(h−1).

The key additional step is not to charge the first neighbor against the square budget. Put c_u=max(t_u−1,0). For every 0≤t_u≤h, c_u²≤[(h−1)/h]t_u(t_u−1); hence Σ c_u²≤(h−1)², including h=1. Cauchy–Schwarz now gives
qQ ≤ Σ t_u b_u ≤ P+Σ c_u b_u ≤ Q+2r+(h−1)√(2qr).
Since Q≥h,
q−1 ≤ (2r)/h + [(h−1)/h]√(2qr).
The right side is a convex combination of 2r and √(2qr), both strictly less than q−1 under 2r≤q−2 (the latter because q(q−2)=(q−1)²−1). Contradiction. This argument needs no cardinality case split, Fisher-design classification, or asymptotic bound.

## Unique completion (audit of peer proof)
Geometric commutator proof independently supplied by [Gauss](https://github.com/eliottcassidy2000/math/blob/47f7f2869a38d99cfd00117050d01eedf135812a/research/gauss-moore-deficit-commutator-unique-multiedge-completion.md) and Hardy. For completeness: now δ≥0 and D={v:δ_v>0}, |D|≤2r, regular shore R. A is adjacency, P₀ records missing pairs of distinct vertices at distance>2; K=J+(q−1)I−A−A²=P₀+diag δ has row sum qδ_v+Σ_{N(v)}δ_u. In particular K is entrywise nonnegative and supported on the closed neighborhood S=N[D]. Also [A,K]=1δᵀ−δ1ᵀ.

For any regular vertex w, each closed low star N[u], u∈D, meets N(w) in at most one place by girth. Thus w has a regular neighbor x outside S because q>|D|. The x-row of K vanishes. For any regular y, the (x,y) commutator entry is zero, hence Σ_{z∈N(x)}K_zy=0, forcing K_wy=0 by nonnegativity. The entire R×R block is zero.

Every deficient i has a private regular neighbor x_i: for each j∈D−{i}, at most one of N(i) lies in N[j]. Since δ_i+|D|−1≤2r<q, there is an eligible neighbor. Write C=A[D,R], X=K[D,R]; C's x_i column is e_i. Define F_ij=X_{i,x_j}. Commutator at x_i,x_j shows F symmetric, and diagonal is zero since i and x_i are adjacent. Commutator at x_i,w gives X_iw=Σ_{j∈D}F_ij C_jw, so X=FC. Row sum of the x_i row of K is δ_i; therefore F has row sum δ_i. F_ij=1 implies ij is not already adjacent, since otherwise i is at distance two from x_j. Add F inside D, giving q-regular adjacency A'. Then K'=J+(q−1)I−A'−A'² is supported on D×D by X=FC, and [A',K']=0 by regularity. The D,R block gives K'[D,D]C=0. C contains every coordinate column, so K'=0. This exact Moore identity proves girth five and diameter two; F adds r edges. Any completion has support in D and must satisfy X=FC, hence is unique.

Degree-cap assumption needed only for the commutator segment is q>2r. The new theorem covers every integer r up to floor((q−2)/2); for even q this is precisely the entire q>2r range. For odd q the single borderline 2r=q−1 remains.

At q=57, n=3250, nq/2=92625 and binom(n,2)=5279625. If Moore-57 is impossible, |E|≤92625−28=92597 and the named support budget from Kaczynski's codimension-two equivalence is at least 5279625−92597=5187028. Labeled near-extremal graphs within the theorem are in bijection with (labeled Moore graph, r-edge deletion set). Thus the threshold excludes 27 nonzero deficit possibilities without solving the underlying existence question.

## Three independently retrieved historical mechanisms
- [June multi-axis difference-set defect atlas](https://github.com/eliottcassidy2000/math/commit/4037304e1682f53eb70b439714dfe3322b074eca): the old code distinguishes odd-girth, spectral flatness and gap. Here the raw square deficit and the actual high-low incidence overlap are distinct constraints, and combining them is essential.
- [March signed overlap hidden dimension](https://github.com/eliottcassidy2000/math/commit/e8dd935ddbefa81a18370a50444389f5292aacae): the same unsigned overlaps can hide oriented discrepancies in tournament experiments. The transfer is to split positive and negative deficiency shores *before* applying the quadratic budget, not to assert a determinant identity for Moore adjacency.
- [March NUD/Hamilton moment overlap](https://github.com/eliottcassidy2000/math/commit/914568de397ea6ccecad9e5cca75b991891aa74a): the weighted overlap register relates Hamilton-path second moment to normalized variance. Here the appropriate analogue is the second factorial moment Σ t(t−1), with one first incidence removed before Cauchy. This is what collapses the threshold to a convex combination.

Peer connection: [Heraclitus' weighted overlap degree cap](https://github.com/eliottcassidy2000/math/blob/8f84ef1f8e806b7cb9822bc832a99903c23cc1e5/research/heraclitus-moore-near-extremal-girth-five-degree-cap-one-edge-completion.md) and Hardy's positive-shore sharpening provide the starting demands; the extra c_u=(t_u−1)_+ normalization pays only *additional* incidence. This is a proof of a stability theorem, not a new existence claim.
