# Three fixed-discount regimes for the all-zero overlap distance transform

Take a uniformly random target word of L aligned blocks, with A≥2 block symbols and zero probability p=1/A. Let D_L be its undirected shift distance from the all-zero entrance and C_L=L−D_L its saving. This is a transform of the *uniform reference*, not a model of prime gaps. [Riemann's zero-run formula](https://github.com/eliottcassidy2000/math/blob/5d870d57abdbf00efd6093719c61cee00e7a0881/research/riemann-gilbreath-zero-entrance-shift-distance.md) prices a surviving zero run with l letters before it and r after it by l+r+min(l,r). [Neményi's boundary limit](https://github.com/eliottcassidy2000/math/blob/f8042be6d24b6d350f45526b1876589c3ff65c81/research/nemenyi-gilbreath-zero-entrance-distance-boundary-limit.md) gives C_L→C, the maximum of two independent endpoint scores. [Heraclitus's exact renewal series](https://github.com/eliottcassidy2000/math/blob/249eb397975409a0858d42db8e8473378bb6a1aa/research/heraclitus-gilbreath-endpoint-renewal-dyadic-series.md) gives the one-end tail (1+p)p^t+O_p(p^(3t)).

At a fixed geometric ratio q, the transform for the [all-shell discounted lower bound](https://github.com/eliottcassidy2000/math/blob/ffb4b2409b50faca58b318d11613115248ce1348/research/cauchy-gilbreath-overlap-all-distance-shells.md) has three regimes:
\[
E[q^{D_L}]\sim
\begin{cases}
q^L E[q^{-C}], & q>p,\\
2(1-p^2)Lp^L, & q=p,\\
p^L K_A(q), & q<p,
\end{cases}
\]
where f(q)=(1−q)/(1−Aq) and
\[
K_A(q)=2f(q)-1+
\left(\frac{A-1}{A}\right)^2
\frac{A^2q^3}{1-A^2q^3}\,\frac{1+Aq}{1-Aq}.
\]
In the first regime ordinary boundary savings control the answer. In the last, rare targets within O(1) steps of the entrance control it; inserting the limiting saving law there would give an infinite expectation.

## Uniform tail and the critical band

For C_L≥t, a favorably located zero run beginning j blocks from the nearer end must have at least t+j zeros. Summing the two geometric series over j≥0 gives a bound 2p^t/(1−p), uniform in L,t. This implies uniform integrability for E[q^(−C_L)] when q>p, proving the first line.

In the bulk, min(t,L−t)→∞, the normalized tail P(C_L≥t)/p^t tends to 2(1+p). To see this, retain only starts within J blocks of either endpoint: discarded starts contribute at most 2p^(t+J+1)/(1−p). Each retained one-end event has the same probability as on a one-sided infinite word as soon as t+2J≤L. A pair of opposite events either uses disjoint runs (requiring at least 2t zeros) or overlapping runs whose union covers at least L−2J blocks. Their intersection contributes o(p^t) with J fixed in the bulk, even after summing the finitely many pairs. Now take J→∞ and use the one-end tail. The exact integer tail-sum identity yields
\[
E[p^{-C_L}]=1+(1-p)\sum_{t=1}^L p^{-t}\Pr(C_L\ge t)
          \sim 2(1-p^2)L
\]
by boundedness and the bulk limit.

## The rare-target generating function

For each fixed distance cutoff d and L>2d, a word with D_L≤d must have every nonzero letter in the first or last d positions, by the zero-run formula. Let l,r be the extents of its nonzero letters from the left and right, with extent zero on an empty side. The run of zeros between those extents is the only run that can give distance ≤d: all eligible runs must contain the central interval [d+1,L−d]. It gives distance exactly l+r+min(l,r). The number of choices for extent j is n_0=1 and n_j=(A−1)A^(j−1) for j≥1. Thus coefficientwise the sphere polynomial stabilizes to
\[
\sum_{l,r\ge0} n_ln_r q^{l+r+\min(l,r)}.
\]
For q<p the uniform tail bound gives a summable envelope after dividing E[q^(D_L)] by p^L: the count at distance d is O(p^(-d)). This justifies taking the coefficientwise limit inside the sum. Splitting the series into zero extent, equal positive extents, and unequal positive extents gives K_A(q).
