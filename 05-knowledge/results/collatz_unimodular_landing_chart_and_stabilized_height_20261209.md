# The unimodular landing chart reads the next input bit

The [square-block Jacobian calculation](https://github.com/eliottcassidy2000/math/blob/b896e8727c3d142f5e7a33cdd21cd2554cf0f24f/05-knowledge/results/two_winding_26_square_runs_1105_and_quadratic_anchors_20261209.md) separated an invertible chart, a projection that introduces a sheet, and an integral landing condition. For Collatz, keep the exact affine line and the sheet coordinate; do not take a modulus and then infer real boundedness.

## An exact cross-scale bridge

Use the shortcut map \(T\), allowing \(T(0)=0\) only for coding. A finite parity word of length \(h\), with \(b_h\) odd steps, has affine formula
\[
2^h y=3^{b_h}x+C_h.
\]
Let \(r_h\in[0,2^h)\) be the least nonnegative input residue, and let \(u_h=T^h(r_h)\). Then **exactly** \(0\le u_h<3^{b_h}\). More strongly, for a new parity bit \(\epsilon\) write \(r_{h+1}=r_h+q_h2^h\), with
\[
q_h=\epsilon-(u_h\bmod2)\pmod2,\qquad q_h\in\{0,1\}.
\]
The two possible lifted inputs land at \(u_h\) and \(u_h+3^{b_h}\) after the old word; the landing has parity \(\epsilon\) for exactly this \(q_h\). Therefore
\[
u_{h+1}=\frac{3^\epsilon(u_h+q_h3^{b_h})+\epsilon}{2},\qquad b_{h+1}=b_h+\epsilon.
\]
The strict bound on canonical landings follows by induction starting with \(r_0=u_0=0\). For \(q_h=0\), the next landing is in the lower half of its interval \([0,3^{b_{h+1}})\); for \(q_h=1\), it is in the upper half. To see strictness in the first case when \(\epsilon=1\), use \(u_h\le3^{b_h}-1\), giving \(3u_h+1\le3^{b_{h+1}}-2\). Thus **the lower/upper-half choice of the next canonical landing is the next binary digit of the input itself**, not an average or a new parity bit. This is an exact mixed-radix form of the [binary parity conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf).

Put \(s_h=u_h/3^{b_h}\), so \(s_{h+1}=(s_h+q_h)/2+\epsilon/(2\cdot3^{b_{h+1}})\). A path stabilizes to an ordinary nonnegative integer iff these landings eventually stay in the lower half; in fact this is also equivalent to \(s_h\to0\). For the latter direction, if \(q_h=0\) eventually, the additive term tends to zero (either infinitely many odds and \(b_h\to\infty\), or no more odds), and the contraction halves the fractional coordinate. The other direction is immediate from the exact half test. Positivity is the separate requirement that some input bit is 1.

## The real target inside the lower half is much thinner

At the same stabilized input \(n\), normalize the carry:
\[
\frac{2^h u_h}{3^{b_h}}=r_h+\frac{C_h}{3^{b_h}}.
\]
If the positive input survives above the coefficient line at every scale, its orbit is divergent by the [previous equivalence](https://github.com/eliottcassidy2000/math/blob/f56106e92f96f5fb0c782b5b8b53eaebd5266512/05-knowledge/results/collatz_zero_padded_address_and_two_staircase_comparison_20261209.md), and the sum of logarithmic corrections is finite. Once \(r_h=n\), the left side tends to \(n\exp(B_\infty)\), a finite positive constant. In particular every such survivor must meet the much narrower condition \(s_h=O(2^{-h})\), not just \(s_h<1/2\) at every sufficiently large \(h\).

For the [moving-zero growing bank](https://github.com/eliottcassidy2000/math/blob/2fda52b01a894eef24edd59cf36552a2516abf4a/05-knowledge/results/collatz_fifteen_gate_and_injective_survivor_tensor_20261209.md) of 15 affine packets of slope \(243/128\), the normalized additive carry is uniformly bounded for every finite packet word: with offsets \(\le601/128\), the geometric sum gives \(\le601/(243-128)=601/115\). At depth \(L\), if \(s_{7L}\le M/128^L\), the injective landing residues counted in the bank lie among \(\le1+M(243/128)^L\) integer columns, out of \(15^L\). Thus a fixed real landing bound eliminates all but an exponentially small fraction of the symbolic tensor. If a literal input bound is supplied, reconstruction yields at most one word for each input; this is not made smaller than one by the column estimate. No positive stabilizing survivor is produced or excluded by that estimate alone.

## What the planar Jacobian picture contributes

Because \(\gcd(2^h,3^{b_h})=1\), choose \(a,d\in\mathbb Z\) with \(2^h a+3^{b_h}d=1\). Then
\[
(x,y)\longmapsto (a x+d y,\ 2^h y-3^{b_h}x)
\]
is an integral linear Jacobian-one chart. The second coordinate is exactly \(C_h\). In the first coordinate, adding the primitive displacement \((2^h,3^{b_h})\) adds precisely one sheet. The original determinant presentation
\[
\det\begin{pmatrix}2^h&r_h\\3^{b_h}&u_h\end{pmatrix}=C_h
\]
does not change when an integral multiple of column one is added to column two. The next refined scale has to pick exactly one such lift, and its bit is read from the half interval as above. A determinant measurement cannot perform that pick.

In normalized coordinates, lift each landing branch to a planar affine map
\[
(s,t)\longmapsto(s/2+q_h/2+\epsilon/(2\cdot3^{b_{h+1}}),\,2t).
\]
Its Jacobian is one, even while the first coordinate shrinks and the second expands. Thus local area preservation is entirely compatible with an unbounded coordinate. This is the precise limitation of transferring a constant-Jacobian argument without a global properness or height bound. This affine map is invertible; it is not a Keller counterexample.

## Flat tilings and spherical closure: exactly where the extra equation lives

For regular faces of size \(p\) and \(q\) meeting at a vertex, the local turning defect is \(2\pi-q(p-2)\pi/p\). Setting it to zero gives precisely the three regular Euclidean tilings \((p,q)=(3,6),(4,4),(6,3)\). Positive defect, together with the spherical topology, gives the five Platonic cases \((3,3),(3,4),(4,3),(3,5),(5,3)\). On the sphere the **global** constraint is \(\sum_v\mathrm{defect}(v)=4\pi\), from Euler and face/edge incidences; this is what prevents a locally repeatable tile from being repeated forever. See [regular tilings and spherical closure](https://pmc.ncbi.nlm.nih.gov/articles/PMC3438570/). Here 2 and 3 refer to planar versus solid geometry, not degrees of all their edge graphs. The Collatz chart has an exact local conservation and an exact binary sheet selection, but no analogue has been proved of a global closed-surface equation that caps the growth of a positive survivor. The thinner landing target is a place to try to prove one, not evidence that positive curvature has already been established.
