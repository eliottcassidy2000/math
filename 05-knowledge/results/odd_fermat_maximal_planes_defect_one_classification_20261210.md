# An odd number of affine power slots has only one possible defect block

**PROVED.** The [five-slot rational Pollock rigidity](cauchy_pollock_affine_cubic_cancellation_two_pairs_20261210.md) says that maximal-rank cubic cancellation leaves two opposite pairs and a zero row. This extends that result to every odd number \(2d+1\) of slots, for every odd degree \(m\ge3\). The mechanism is a rank-one defect in the polar form, not a parity reduction in dimension \(d\). The small rational five-cubic theorem is used as the only rank-two cubic input.

Let \(W\subset F^{2d+1}\) be a \(d\)-dimensional linear subspace with \(\sum_i x_i^m=0\) identically on \(W\), over \(F=\mathbb Q\) or \(\mathbb R\). Over \(\mathbb Q\), after permuting the coordinates,
\[
 W=\{(x_1,-x_1,\ldots,x_d,-x_d,0):x_i\in\mathbb Q\}.
\]
Consequently the number of rational projective \((d-1)\)-planes on this Fermat hypersurface is exactly \((2d+1)(2d-1)!!\). Over \(\mathbb R\) the possible coordinate block types are:
1. \(d\) opposite pairs and one zero coordinate;
2. \(d-1\) opposite pairs and a proportional three-coordinate block of nonzero real coefficients summing to zero in the \(m\)-th powers;
3. **only for \(m=3\)**: \(d-2\) opposite pairs and one rank-two, five-coordinate block with five distinct projective linear forms whose cubics cancel.

The third type is genuinely real, not rational. These classifications concern affine leading terms, not nonlinear substitutions or unrestricted additive representations.

## Rank and the polar defect

Discard identically zero coordinates and choose \(v\in W\) with every remaining coordinate nonzero, possible over an infinite field. Normalize to \(U=\operatorname{diag}(v_i^{-1})W\), which contains the vector \(1\). On the active coordinates put
\[
 \langle u,w\rangle=\sum_i v_i^m u_iw_i .
\]
Polarization of the Fermat identity with \(m-2\) copies of \(1\) makes \(U\) totally isotropic for this nondegenerate form, so the number of active coordinates is at least \(2d\). Polarization with \(m-3\) copies of \(1\) also gives \(\langle uw,z\rangle=0\) for \(u,w,z\in U\), where multiplication of vectors is coordinatewise. Thus \(UU\subseteq U^\perp\).

If there are \(2d\) active coordinates, \(U^\perp=U\): \(U\) is a unital subalgebra of the coordinate algebra. Such a subalgebra consists of the vectors constant on the blocks of a partition. Indeed choose a vector in it with different values on every pair of its distinct coordinate functionals, and use polynomial interpolation in that vector to obtain the separate block idempotents. There are \(d\) blocks. Each must have at least two coordinates because a block idempotent in the Fermat identity forces \(\sum v_i^m=0\) across that block. Hence all are pairs, with \(v_i=-v_j\) over either real field. This proves type 1.

If all \(2d+1\) slots are active, \(U^\perp/U\) is one-dimensional, and its induced bilinear form is nondegenerate. Choose \(e\in U^\perp\) representing it. Define the symmetric bilinear \(\beta(u,w)\) by \(uw\equiv \beta(u,w)e\bmod U\). Associativity and coordinatewise multiplication give
\[
 \langle u w,y z\rangle=\langle u y,w z\rangle
 \ \Longrightarrow\
 \beta(u,w)\beta(y,z)=\beta(u,y)\beta(w,z).
\]
Indeed the radical of the restricted form on \(U^\perp\) is \(U\), and \(\langle e,e\rangle\ne0\). Thus all \(2\times2\) minors of \(\beta\) vanish, so it has rank at most one.

If \(\beta=0\), \(U\) is again a coordinate subalgebra. The \(d\) blocks each need at least two coordinates and there is precisely one slack coordinate, so one block has size three and the rest size two. This gives type 2. Over \(\mathbb Q\) the triple is impossible by the odd-exponent case of [Fermat's last theorem](https://doi.org/10.2307/2118559), with one term moved to the other side.

## Rank-one defect localizes to five coordinates

Now let \(\beta\ne0\), and let \(U_0\) be its radical, of codimension one in \(U\). It contains \(1\), and \(uU\subseteq U\) for \(u\in U_0\). In fact \(U_0\) is itself a subalgebra. For \(u,w\in U_0\), \(uw\in U\); also \(ue\in U^\perp\), since \(\langle ue,z\rangle=\langle e,uz\rangle=0\) for all \(z\in U\). Therefore for \(z\in U\),
\[
 \langle (uw)z,e\rangle=\langle wz,ue\rangle=0,
\]
as \(wz\in U\) and \(ue\in U^\perp\). This forces \(\beta(uw,z)=0\) and \(uw\in U_0\).

The \(d-1\) block idempotents of \(U_0\) multiply \(U\) into itself. They split \(U\) into coordinate-supported subspaces on those blocks, each of dimension at least one. Exactly one block has dimension two, since \(\dim U=d\); all the others are one-dimensional. A one-dimensional block needs at least two coordinates; the two-dimensional block needs at least four by the polar rank bound. If the two-dimensional block has only four, its normalized span is itself a subalgebra by the now-even argument, as are all one-dimensional blocks. Then \(U\) is a subalgebra and \(\beta=0\), contradiction. With only one excess coordinate, the two-dimensional block must therefore have five active coordinates, and all other blocks are pairs.

Group the five linear forms of that block into distinct projective directions. Up to \(m+1\) distinct binary linear-form powers are linearly independent: in a generic coordinate chart take forms \(X+t_iY\) and use the Vandermonde minor of the first coefficient rows. So if there are at most \(m+1\) directions, each group must cancel internally, with at least two slots per group. Rank two and five slots then give exactly two groups. Their normalized span is constant on the two groups, again a subalgebra and a contradiction. Thus the genuinely rank-one defect is only possible for \(m=3\), with five distinct directions, giving type 3. Over \(\mathbb Q\) the cited five-slot theorem excludes this entirely. Over \(\mathbb R\), any five distinct real \(t_i\) give examples: weight \((X+t_iY)^3\) by \(\prod_{j\ne i}(t_i-t_j)^{-1}\), whose first four moments sum to zero by degree-four interpolation, then absorb each real coefficient into its cube-root scaling.

For rational tetrahedral sums at maximal rank, the leading linear forms therefore have the opposite-pair pattern and one constant singleton for every odd arity, not only arity five. The constants and integrality constraints in the lower-degree remainder are still needed. At arity \(2d+2\), the quotient \(U^\perp/U\) can be two-dimensional; the rank-one argument here no longer classifies that defect.
