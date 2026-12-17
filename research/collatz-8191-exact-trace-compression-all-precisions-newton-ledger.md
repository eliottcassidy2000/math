# Exact degree reduction at every precision for the 8191 Pell trace

The [finite degree ladder](https://github.com/eliottcassidy2000/math/blob/e3d4919f085e2213e844afd29aa152cdb0cda47a/research/hardy-collatz-8191-higher-precision-three-label-degree-ladder.md) turns the 195-residue benchmark into five trace nodes. The reduction works over **every** ring \(\mathbb Z/p^r\), not just on the first residue layer. It gives a factoring-free exact degree test after the first characteristic threshold and proves that the linear ladder cannot continue unchanged through \(r=p\).

## Exact trace compression over the ring

Let \(T(s)\) be the monic degree-39 trace, let \(p=8191\), and fix any three labels in \(\mathbb Z/p^r\), constant on their marked groups. There are 195 distinct marked raw residues and five trace values; every trace value has exactly 39 distinct preimages by degree. Hence these preimages are simple. Every lift of a marked trace value mod \(p^r\) has 39 distinct inverse images in its original simple-root disks by Hensel. They are all realized by the raw Pell board, which fills every lift of each raw residue.

Write any raw-input polynomial uniquely as
\[
F(s)=\sum_{i=0}^{38}s^i h_i(T(s)).
\]
This is triangular monic division, valid over the ring, and the summands have different degree classes mod 39. For any marked value \(z\) of \(T\), evaluate at its 39 inverse images. The 39 by 39 Vandermonde matrix is invertible because all differences are units. If the required report has value \(c(z)\), this forces \(h_0(z)=c(z)\) and \(h_i(z)=0\) for \(i>0\). Conversely composing a valid five-node polynomial works. Thus **the exact optimal raw degree is 39 times the exact five-disk degree**, including optimized rather than fixed output labels, for all \(r\ge1\).

## Five-disk Newton ledger, valid beyond the derivative cutoff

Take the five representatives \(a_i\), and list \(a_i+pt\) in rounds \(t=0,1,2,\ldots\), one per disk in a fixed order. Denote the successive nodes \(z_j\), and set \(G_j(Z)=\prod_{k<j}(Z-z_k)\). At the node \(z_j=a_i+pt\), the valuation of \(G_j(z_j)\) is exactly
\[
w(t)=t+v_p(t!).
\]
The same valuation is a lower bound for \(G_j\) everywhere on the entire five-disk domain: all disks already have at least \(t\) consecutive representatives, and the product of \(t\) consecutive integers is divisible by \(t!\). Thus a polynomial in Newton coordinates \(\sum c_jG_j\) vanishes on the domain mod \(p^r\) **if and only if** \(c_j\) is divisible by \(p^{\max(0,r-w(\lfloor j/5\rfloor))}\) for every \(j\). Necessity follows by evaluating sequentially at the nodes and subtracting earlier terms, already known to vanish everywhere.

Let \(m\) be the first round with \(w(m)\ge r\). Compute the unique degree-\(<5m\) monic-Newton interpolant for the required labels at the first \(5m\) nodes (over \(\mathbb Q_p\), or using exact arithmetic with unit denominators). Its coefficients are p-integral: the five monic disk products of degree \(m\) are pairwise comaximal over \(\mathbb Z_p[Z]\), so CRT interpolates the five constant remainders there. The polynomial is already a valid report on every disk, since the difference from that disk's label is divisible by its entire disk product. Its minimal degree modulo \(p^r\) is the **largest index with nonzero Newton coefficient at the weighted precision above**. For variable labels, each coefficient is linear in their differences. This is an exact ring computation; it never replaces vanishing as a function with unweighted formal derivative conditions.

## The ladder provably changes at the first characteristic wall

At \(r=p\) the mod-p requirement is the order-p Hermite condition: evaluate a disk at \(z=0,\ldots,p-1\) in the coordinate \(a_i+pz\); the Vandermonde determinant is a unit. If \(h_1\) interpolates the labels modulo p on the five trace nodes, the unique order-p Hermite interpolant is \(h_1^p\). Thus the least possible **mod-p reduction** degree is exactly \(117p\) on raw inputs for optimally relabeled outputs, and \(156p\) for the fixed output digits. Do not confuse this with the actual mod-\(p^p\) degree. However, the usual successive p-adic Hermite corrections now start with that much lower reduction. Their raw degrees are bounded above by \(195(p-1)-1=195p-196\). This is an upper bound on the actual degree for both versions, strictly better than extending either old line (\(195p-78\) or \(195p-39\)). For \(r>p\), the factorial in the exact ledger is essential.

This is a compression and interpolation result on the marked Pell board, not a test that settles Collatz.
