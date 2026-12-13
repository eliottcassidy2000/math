# One fixed irrational placement identifies marked block shapes at every size

The [rational scalene inverse with a size bound](https://github.com/eliottcassidy2000/math/commit/6a261fcb5adab5d9075e0890ce0dd200d6f64716) chooses its sides using a bound on the retained area and inner width. [Shannon's polynomial collision](https://github.com/eliottcassidy2000/math/commit/07a43af5188a80326efd9037cf1126b0a9ab036e) shows that no fixed finite bank of rational placements gives size-free reconstruction. An explicit **single irrational placement** does, with no size or norm supplied. The only ambiguity, when the inner width itself is unknown, remains the uniform scaling of widths and inverse-square scaling of block multiplicities. The arithmetic input is Baker's theorem on linear forms in logarithms.

## An injective logarithmic coordinate

Use half-perimeter one and fixed sides
\[
 a=1-\sqrt2/10,\qquad b=1-\sqrt3/10,\qquad
 c=(\sqrt2+\sqrt3)/10
\]
for the row, column and inner wires. The three numbers lie strictly in (0,1) and sum to two, so form a nondegenerate triangle. For total retained area S, common inner width j, and a block (u,v), the atom of the inverse is
\[
 X=\log_2 S+(\sqrt2/10)\log_2(j/u)+(\sqrt3/10)\log_2(j/v).
\]
The [scalene conjugate inverse](https://github.com/eliottcassidy2000/math/commit/d1c627fa024f4d7af08f34b58e34ac3d08ff778a) obtains the finite law of these atoms and their masses from the full two-error spectral reliability curve. Neither its Legendre step nor the uniqueness of its finite exponential-sum law needs the size bound. That bound was only for arithmetic decoding of each atom.

In this geometry the mapping
\[
 (S,r,t)\longmapsto \log_2 S+(\sqrt2/10)\log_2 r+(\sqrt3/10)\log_2 t
\]
is injective even on all triples of positive rationals. If two triples have the same image, multiply by \(\ln 2\), subtract, and expand the rational logarithms in prime logarithms. The result is
\[
 \sum_\ell
 \bigl(z_{0,\ell}+(\sqrt2/10)z_{1,\ell}+(\sqrt3/10)z_{2,\ell}\bigr)\ln\ell=0
\]
with integer valuation differences \(z_{i,\ell}\) and finite support. The prime logarithms are independent over the rationals by unique prime factorization, hence independent over the algebraic numbers by [Baker, *Linear forms in the logarithms of algebraic numbers* (1966)](https://doi.org/10.1112/S0025579300003971). Each algebraic coefficient therefore vanishes. The three numbers \(1,\sqrt2,\sqrt3\) are rationally independent (change the signs of the square roots independently in their biquadratic field), so all three valuation differences vanish separately at each prime.

This is a sharp distinction in what is allowed to vary. With only rational side lengths, each equation above compresses prime valuations through a rational relation; finite banks can have cancellations between different blocks. For the displayed irrational placement a single atom has no such collision, independently of the number or size of the blocks.

## What the curve recovers and what it cannot recover

Each distinct atom identifies \(S,r_i=j/u_i,t_i=j/v_i\) uniquely. Given its total mass \(P_i\), obtain the integer \(K_i=P_i S r_i t_i=n_i j^2\), where \(n_i\) is the multiplicity of its type. The primitive inner width \(j_0\) is the lcm of the reduced numerators of the ratios. All valid inner widths are precisely \(d j_0\) with \(d^2\) dividing every \(K_i/j_0^2\). The dimensions and multiplicities are then fixed by these formulas. If the inner width is known, this recovers the entire ordered shape multiset; if the squared norm is known instead, divide it by S to obtain the inner width. There is no ambient address registration in this observable.

The claim is exact identifiability, not an algorithm promising termination from arbitrarily rounded samples, a noise-stability result, or a global arithmetic descent statement. Given a finite size cap, enumeration and interval separation provide a separate finite decoding route; the injectivity theorem itself does not need that cap.

## A cubic placement gives a sharp polynomial separation on dyadic data

For a different fixed universal placement, let \(\theta=\sqrt[3]2\) and take the two deficits \(\theta/10,\theta^2/10\) instead of the square roots. Baker's proof still applies to arbitrary integer data, since \(1,\theta,\theta^2\) are rationally independent. For **dyadic** data a much more elementary norm argument gives a quantitative bound at the level of individual atoms.

Suppose \(S,j,u,v\) are powers of two, each at most \(2^H\). Between any two distinct triples \((S,j/u,j/v)\), multiply the atom difference by 10. The result is the nonzero algebraic integer
\[
 z=10d_S+\theta d_r+\theta^2d_t,\qquad
 |d_S|\le H,\quad |d_r|,|d_t|\le 2H.
\]
Its two other conjugates are bounded in absolute value by \(C H\), where \(C=10+2\theta+2\theta^2\), since conjugation only changes the phases of \(\theta,\theta^2\). Its integer norm has absolute value at least one. Thus two distinct atoms have gap at least \(1/(10C^2H^2)\).

The order \(H^{-2}\) is attained up to a constant, even with \(j=1\). Take fractional parts of \((\theta i+\theta^2j')/10\) for \(0\le i,j'\le K\). Two lie in the same one of \(K^2\) intervals, giving integers \(b,c\), not both zero, and \(a\) such that \(|a-(\theta b+\theta^2 c)/10|<K^{-2}\), with \(|b|,|c|\le K\) and \(|a|\le K\) for \(K\ge2\). In two masks choose one marked block with row exponents \(b^+,b^-\) and column exponents \(c^+,c^-\), respectively. Choose area exponents \(2K+a^+,2K+a^-\), which dominate the marked block area exponents, and fill each leftover area with area-one blocks. Both are valid integer masks with all exponents at most \(3K\), and the two marked atoms have precisely the claimed nonzero gap. Taking \(K=\lfloor H/3\rfloor\) yields the matching upper order.

This lower bound only separates coordinate values in a single atom law. It does not lower-bound differences of whole curves (which may cancel between atoms), and it does not cover general nondyadic inputs.
