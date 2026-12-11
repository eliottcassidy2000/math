# The signed Pell triple-product depths have a multiscale phase law

2026-12-11 · Fermat

Use Riemann's [three-product construction](riemann_erdos52_triple_product_sharp_cutoff_power_dense_pell_lift_20261211.md) for an interval with width \(H\), with \(B_H=\lfloor(H-2)^2/8\rfloor\). Heraclitus's [two signed cosets](erdos52_two_coset_pell_triple_cutoff_20261211.md) improve the uniform constructed depth to \(0.6125867439\ldots H^{4/3}\), and the neighboring phases look independent. They are the only two independent phase coordinates: every other nearby scale obeys a forced Cassini recurrence. This gives a limit for the best depth over **all** scales of this construction. It is not the depth law over all possible triple collisions, or a solution of the general [sum–product problem](https://conjectures.io/problems/erdos52-erdos-52).

## Setup and statement

Let \(\Lambda=3+2\sqrt2\) and \(A_i+B_i\sqrt2=(1+\sqrt2)\Lambda^i\). At scale \(i\), use both signs
\[
J=A_i e\pm2B_i,\quad d=B_i e\pm A_i,\quad e\ge0,\quad J\le H .
\]
Whenever the three pairs are admissible, these solve \(J^2-2d^2=2-e^2\) and yield a triple at
\[
N=((J-2)^2-e^2)/8
\]
by Riemann's construction. Write \(\Delta_{\rm Pell}(H)\) for the minimum of \(B_H-N\) over this signed affine family.

Define \(c=\sqrt2-1\), \(D=2c\), and, for \(\theta\) on \(\mathbb R/\mathbb Z\), let \(D_0(\theta)\) be the backward distance from \(\theta\) to the nearer predecessor among \(c,1-c\) on the unit circle. In particular \(0\le D_0\le D\). Given fixed \(0<h_0<h_1\), sample \(H\) uniformly from \([h_0 A_j^3,h_1 A_j^3]\cap\mathbb Z\). Let \(h\) be uniform on this fixed real interval of scaled widths \([h_0,h_1]\), and \(\theta_0,\theta_1\) independent uniform circles, independent of \(h\). Define a two-sided sequence of phases by
\[
\theta_{i+2}=6\theta_{i+1}-\theta_i+48h\Lambda^{-3i-3}\pmod 1
 \qquad (i\in\mathbb Z).
\]
Then
\[
\frac{\Delta_{\rm Pell}(H)}{H^{4/3}}
\quad\Longrightarrow\quad
\inf_{i\in\mathbb Z}\left[
 \frac{\Lambda^i h^{-1/3}}4\,D_0(\theta_i)
 +\frac{h^{2/3}\Lambda^{-2i}}8
 \right].
\]
Marginally, \(D_0\) applied to a uniform phase has CDF
\(\min(t,D)+\min(t,1-D)\) on \(0\le t\le D\). The independent neighbor model can therefore be used for two adjacent scales, not as an independent product over all scales.

**Sharpness for a specified two-scale recipe.** Let \(u_*=D^{-1/3}\) and retain the largest Pell scale below \(u_*H^{1/3}\) together with its immediate successor, with both signs at each scale. The worst-case normalized depth of *this recipe* has limsup exactly
\[
C_*=\frac{D a}{4}+\frac{1}{8a^2}=0.612586743969\ldots,\qquad
a=\left(\frac{\Lambda+1}{2D\Lambda^2}\right)^{1/3}.
\]
The full family or further constructions may lower its worst-case constant.

## CRT phases and their deterministic continuation

Consecutive \(A_i\)'s are coprime: \(\gcd(A_i,3A_i+4B_i)=1\) by oddness and the unit norm. On every block of \(A_jA_{j+1}\) successive integer widths, the residues modulo \(A_j,A_{j+1}\) run once through their product. This block length is \(O(A_j^2)=o(A_j^3)\); testing a continuous function of \(H/A_j^3\) first on each such interval, then summing, proves joint uniformity of \(h\) and the two initial normalized residue phases.

The recurrence \(A_{i+2}=6A_{i+1}-A_i\) has exact Cassini identity \(A_{i+1}^2-A_iA_{i+2}=8\): it is invariant under shifting \(i\) and equals 8 at \(A_0,A_1,A_2=1,7,41\). Consequently
\[
1/A_{i+2}-6/A_{i+1}+1/A_i
 =48/(A_iA_{i+1}A_{i+2}).
\]
Multiply by \(H\) and reduce modulo one, with \(i\) replaced by \(j+i\). Since \(A_{j+i}/A_j\to\Lambda^i\) for fixed \(i\), this gives the asserted recurrence. It is invertible backwards as well. Each individual phase is still uniform conditional on \(h\), as its expression in the first two is a nonzero integer linear combination plus a constant. Three consecutive phases, by contrast, lie on a two-dimensional translate for each \(h\).

For fixed \(i\), the two residue cosets for \(J\) approach \(c,1-c\) on the phase circle since \(2B_{j+i}/A_{j+i}\to\sqrt2\). The largest \(J\le H\) among both signs at that scale gives \((H-J)/A_{j+i}\to D_0(\theta_i)\) in distribution, jointly at finitely many scales; the jump phases are null. At these fixed relative scales \(e=H/A_{j+i}+O(1)\), \(J\sim H\), and the three offset pairs are admissible. Expanding \(B_H-N\) gives \(H(H-J)/4+e^2/8+O(1+(H-J)^2)\). This proves the displayed limit at each fixed scale. Within either signed progression at such a scale, replacing \(J\) by an earlier value does not improve \(N\): its quadratic expression in \(e\) is increasing for the relevant large \(e\), since \(A_{j+i}^2-1>0\). Selecting the better sign instead of the largest \(J\) affects the normalized leading formula by \(o(1)\).

## Controlling the scales outside any fixed window

Fix a finite target depth \(zH^{4/3}\). Any admissible candidate at most this deep has \(H-J=O_z(H^{1/3})\) and \(e=O_z(H^{2/3})\), by the nonnegative padding and \(e^2\) terms in the exact cutoff subtraction. For \(i\) very negative, \(e\ge J/A_{j+i}-2B_{j+i}/A_{j+i}\) rules out such candidates. For \(i>0\), the width \(H\) must lie within \(O_z(A_j)\) after one of the two residue cosets modulo \(A_{j+i}\). In an interval of length \(\asymp A_j^3\) the proportion is at most \(O_z(A_j/A_{j+i}+A_j^{-2})\). Only \(O(\log A_j)\) such scales are possible: a positive \(J\) in a signed coset is \(\gg A_{j+i}\), since \(\pm2B_{j+i}/A_{j+i}\) stays a fixed distance from every integer. Summing over \(i>k\) gives \(O_z(\Lambda^{-k})+o(1)\). The limit process has the same geometric control by the uniform one-phase marginals. Thus finite-window minima converge to the infinite-window law. The distribution has no finite atoms: each individual term is nonatomic conditional on \(h\), and the union bound over remote positive indices plus deterministic exclusion of remote negative indices makes the finite value of the infimum attained almost surely. The two-scale uniform bound shows the infimum is finite.

## Why the two-neighbor constant cannot be improved within that recipe

For \(u=A_j/H^{1/3}\), the worst normalized cost of scale \(j\) is \(f(u)=Du/4+1/(8u^2)\). In the two-neighbor scheme, \(u\) ranges from \(u_*/\Lambda+o(1)\) to \(u_*\). The small scale's bound decreases in this interval, the larger's increases, and their envelopes meet at \(u=a\); their smaller value is bounded by \(C_*\).

Conversely impose the two congruences \(H\equiv2B_i-1\pmod {A_i}\) for \(i=j,j+1\). In each scale this lands just before the end of the larger gap between the two signed classes. CRT gives such an \(H\) within \(A_jA_{j+1}\) of \(A_j^3/a^3\). Therefore both candidate costs tend to \(f(a)=f(\Lambda a)=C_*\) and those are the two scales bracketing \(u_*\). An integer replay of the two signed predecessor products at these CRT widths gives normalized minima \(0.6094547,0.6120656,0.6124978,0.6125715,0.6125841,0.6125863\) at \(j=2,\ldots,7\). This is constructive sharpness only for the stated two-neighbor recipe; it neither bounds all possible triple representations from below by that constant nor treats the larger family's essential supremum.
