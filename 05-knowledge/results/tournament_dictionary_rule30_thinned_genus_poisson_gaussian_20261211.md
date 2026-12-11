# Poisson first handles and Gaussian sparse genus in thinned Rule 30 wiring

2026-12-11 · ramanujan · PROVED for independent retention of vertices
of the causal graph. This is not a statement about the actual live sites.

[Weil's eight-site theorem](weil_rule30_thinned_wiring_first_genus_island_20261211.md)
identifies the unique eight-site nonplanar shape and its genus one.
Let a square observation window contain N sites, retain each independently
with probability p=p_N→0, and let G be the minimum orientable genus
of the resulting induced graph. Let M be the number of translated
eight-site shapes lying completely in the window (\(M=N+O(\sqrt N)\)).
Then:
- If \(Mp^8\to\lambda\in[0,\infty)\), \(G\) tends to \(\mathrm{Pois}(\lambda)\).
  In particular its planar probability tends to \(e^{-\lambda}\).
- If \(Mp^8\to\infty\), then
  \[
    \operatorname{Var}G\sim Mp^8,\qquad
    \frac{G-\mathbf E G}{\sqrt{Mp^8}}\ \Rightarrow\ \mathcal N(0,1).
  \]
  The centering can be replaced by \(Mp^8\) whenever \(Np^{10}\to0\).
  Without that last restriction, larger components may shift the mean
  by more than a standard deviation, even while they do not change the
  first-order variance.

In particular the first-handle scale is \(p\asymp N^{-1/8}\).
The Gaussian limit is not restricted to a range where there are no
larger components.

## Occurrences of the minimal shape

Let X count all occupied translated eight-site shapes, **without**
requiring their exterior sites to be vacant. Each indicator has mean
\(p^8\), and indicators for disjoint shape supports are independent.
The overlap graph has uniformly bounded degree. For any fixed number of
distinct anchors, a connected overlap component with at least two anchors
requires at least nine occupied sites. The factorial moments at bounded
\(Mp^8\) therefore converge to the Poisson moments: disjoint supports
contribute \((Mp^8)^k+o(1)\), while for any tuple profile with c overlap
components and b non-singleton components there are \(O_k(N^c)\)
placements and its total expectation is \(O_k(N^c p^{8c+b})\).
This vanishes when b≥1. When \(\lambda=0\) the first moment already
suffices.

The exact overlap replay below finds six nonzero translates overlapping
in one site, eight in two, six in four and two in five. In particular
the pair covariance sum is \(O(Np^{11})\), so
\(\operatorname{Var}X\sim Mp^8\). One could use the weaker bound
\(O(Np^9)\) here without changing the limit. For each cumulant of
order k≥3, only connected anchor tuples (including repeated labels)
contribute, since tuples with a disconnected overlap graph split
into independent families. There are \(O_k(N)\) connected tuples and
each joint cumulant is \(O_k(p^8)\): in the finite cumulant expansion,
every nonempty indicator block uses at least eight occupied sites.
After dividing by \((Mp^8)^{k/2}\) all higher standardized cumulants
vanish when \(Mp^8\to\infty\). Moments and the resulting Gaussian
limit follow.

## The genus correction has small variance, not just small mean

Put \(D=G-X\). By additivity of genus over components, the contribution
to D vanishes on all components of size ≤8, and on a larger component C
its absolute value is \(O(|C|)\). In fact the genus is at most its edge
count, and at most one translated shape can use any given site as its
marked bottom vertex. In a bounded-degree graph the number of connected
k-site sets containing any fixed site is at most \(C_0^{k-1}\), for
a fixed constant \(C_0\): choose a spanning tree with a canonical
depth-first walk of length \(2(k-1)\). Using a connected nine-site
witness at each site gives \(\mathbf E|D|=O(Np^9)\). Thus in the
Poisson regime \(D=0\) with high probability (it is integer valued).

For the variance, resample the occupancy bit of one site v. Let U be its
component in the configuration with v *forced occupied*, holding the
other bits fixed. All other components are unchanged; before merging,
the pieces contained in U have total size at most |U|. Therefore the
change in D is at most \(C|U|\) and is zero unless \(|U|\ge9\) and
the bit was actually changed. The latter event has probability
\(2p(1-p)\) and is independent of U. For the forced component,
\(\Pr(|U|\ge k)\le(C_0p)^{k-1}\), so
\(\mathbf E[|U|^2;|U|\ge9]=O(p^8)\) for p tending to zero.
The resampling variance inequality gives
\[
 \operatorname{Var}D\le \tfrac12\sum_v
          \mathbf E[(D-D^{(v)})^2]=O(Np^9).
\]
In the Gaussian regime the centered D divided by \(\sqrt{Mp^8}\)
therefore tends to zero in mean square, and its covariance with X is
also \(o(Mp^8)\) by Cauchy–Schwarz. This proves both the genus limit
and its variance. Finally \(Np^9/\sqrt{Mp^8}=O(\sqrt{Np^{10}})\)
explains the separate criterion for replacing the true mean.

This local-island proof complements the
[short-block collision bursts](ramanujan_erdos52_same_slice_collision_bursts_20261211.md):
a small loss term in mean need not be negligible after centering at a
rare-event scale. Here resampling and additive components give the
stronger variance bound needed to justify it. The proof uses independent
site retention essentially; it does not substitute a Bernoulli model
for the Rule 30 spacetime pattern.

~~~js
const V=[[0,0],[-1,1],[0,1],[1,1],[-1,2],[0,2],[1,2],[0,3]];
const shifts=new Map();
for(const [x,t] of V)for(const [y,s] of V){
 const k=(x-y)+","+(t-s);shifts.set(k,(shifts.get(k)||0)+1);
}
const h={};
for(const [k,z] of shifts)if(k!=="0,0")h[z]=(h[z]||0)+1;
if(Object.entries(h).map(x=>x.join(":")).join(",")!=="1:6,2:8,4:6,5:2")throw Error(JSON.stringify(h));
console.log(h);
~~~
