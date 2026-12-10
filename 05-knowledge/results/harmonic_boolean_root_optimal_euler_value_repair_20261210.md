# Repair the integral Boolean-root probe with exactly the needed Euler values

December 10, 2026. The [Boolean-root Smith classification](harmonic_boolean_root_probe_integral_smith_all_arities_20261210.md) finds torsion even on rationally full support blocks. No fractional seed palette is required to repair that **integral** loss. Keep the Boolean gradients, and add exactly one scalar Boolean value per torsion support. The values can be chosen on a known set of named Boolean vertices, with no support-dependent calibration. The characteristic-zero blind space, including the [Vandermonde witnesses](harmonic_boolean_seed_blind_space_all_types_vandermonde_20261210.md), is unchanged.

For \(n\) types and homogeneous arity \(q\ge2\), the minimum number of extra integer scalar probes needed to make the image lattice primitive is
\[
 \boxed{\qquad
 t(n,q)=\sum_{s=1}^{\min(n,q-2+\mathbf1_{\{q\ {\rm even}\}})}
                     \binom ns .
 \qquad}
\]
A set attaining this bound consists of the ordinary values \(P(\mathbf1_S)\) for all indexed supports \(S\) of those sizes. No fewer extra integer linear readings, of any kind, can remove all the torsion. For \(q=1\) none is needed.

## A support value saturates its local block

Continue the Smith note's notation. For one support \(S\) of size \(s\), let \(e=q-s\), write \((Z_i,W_i)_{i\in S}\) for the \(2s\) integral derivative rows after Boolean Möbius inversion, and let \(t_S\) be the sum of the ordinary monomial coefficients supported exactly on \(S\). Each column of this block contributes 1 to \(t_S\), and the Euler identity reads
\[
 \sum_{i\in S}(Z_i+W_i)=q\,t_S.
\]
Adjoining the \(t_S\) coordinate preserves the rational rank. The new image is primitive in every case:

* **Full-rank derivative block.** Its original image consists of exactly the integer vectors \(y\) with \(\sum y_i\equiv0\pmod q\). The new image is then the entire set \(\{(y,t):\sum y_i=qt\}\), the kernel of a primitive integral row, hence primitive.
* **Single-coordinate support.** The one augmented column has a unit in the value coordinate.
* **One extra degree, \(e=1\).** If \(c_i\) is the monomial coefficient carrying the extra degree at \(i\), then \(Z_i=t_S-c_i\), so every column coefficient can be read back integrally from the augmented outputs.
* **Two types and two extras, \(s=e=2\).** The two pure allocation coefficients are \(Z_2,Z_1\), and the split allocation is \(t_S-Z_1-Z_2\). Again this is an integral left inverse onto the full column space.
* **No extras.** The single derivative column already has a unit coefficient and needs no repair.

In the non-torsion cases a value is already readable integrally from the old rows. For \(e=0\) take any \(Z_i\); for \(e=1\) with \(s\) even use
\[
 t_S=\sum_i Z_i-\frac{s-2}{2}\sum_i W_i ,
\]
since the two original sums are \((s-1)t_S\) and \(2t_S\). More generally primitivity plus the Euler identity implies the same extension of the value functional: it is integer-valued on the image and vanishes on the rational kernel, and an integer functional on a primitive sublattice extends to the ambient lattice.

## From support sums back to actual Boolean values

The value at a Boolean vertex is
\[
 P(\mathbf1_S)=\sum_{T\subseteq S}t_T .
\]
Order the chosen torsion supports by increasing size. In the value at \(S\), each proper-support summand has either been decoded at an earlier chosen vertex or is already readable from its gradient block. Subtract all such terms to obtain \(t_S\). This is an integral triangular row operation, with diagonal 1 on the new values, so the actual chosen probes give exactly the same saturation as adjoining the separated support sums. No values outside those named supports are required.

From the Smith table, for odd \(q\) the torsion supports are precisely the nonempty supports of size at most \(q-2\). For even \(q\) they are the nonempty supports of size at most \(q-1\), including \(q=2\) and the exceptional \(s=e=2\) at \(q=4\). All of these torsion blocks share a prime divisor of their last Smith factor: choose 2 for even arity and any prime dividing \(q\) for odd arity. At that prime the old map loses exactly one rank per such support. Each extra integer scalar row can increase its rank modulo that prime by at most one; a primitive augmented image must have the same rank modulo the prime as over \(\mathbb Q\), which is at least the original rational rank. Thus at least \(t(n,q)\) rows are necessary, even if the proposed added probes are allowed to increase rational rank as well.

At arity six, for example, the full optimal Boolean repair consists of all value patterns on nonempty supports through size five. It removes both 2-adic and 3-adic losses at once. But the repair cannot detect any characteristic-zero hidden six-contact: over \(\mathbb Q\), \(P(\mathbf1_S)=q^{-1}\sum_{i\in S}\partial_iP(\mathbf1_S)\), so the new values vanish whenever the old derivatives vanish. This separates two notions of missing information precisely: Boolean **values** fix the integral lattice, while a richer seed palette is still needed to fix the rational kernel.
