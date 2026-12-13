# A scalene curve recovers the unmarked norm up to the exact inner-width ambiguity

The [scalene block inverse](https://github.com/eliottcassidy2000/math/commit/d1c627fa024f4d7af08f34b58e34ac3d08ff778a) used the total retained area and inner width as marks. A different rational placement removes the need to supply either value. It recovers the total retained area exactly and classifies **all** remaining collisions, within the usual marked matrix block model. The geometry uses only a prior upper bound B for the total retained area and the inner width. No norm measurement is required.

## A balanced-radix placement

Write S for the unknown total retained area, j for the unknown inner width, and (u_i,v_i) for the ordered block widths. Let H=floor(log₂ B); if B=1 the problem is trivial. Choose integers M=2H+1 and D=2(M+1)H+1. With half-perimeter normalized to one, put the three wire lengths at
\[
 a=1-M/D,\qquad b=1-1/D,\qquad c=(M+1)/D
\]
for the row, column, and inner wires. These are positive, less than one, and sum to two; thus the triangle is nondegenerate. In fact the proof works with any known integer H bounding all prime valuations of S,j,u_i,v_i.

As in the preceding inverse, the full precision curve recovers the finite probability law of \(X_i=w_i-\log_2p_i\), with \(p_i=u_iv_i/S\) and the sum of probabilities at coincident atoms. The recovered atoms have positive rational exponentials
\[
 Z_i=2^{D X_i}=\frac{S^D j^{M+1}}{u_i^M v_i}.
\]
For a prime ℓ put \(s=v_\ell(S)\), \(x=v_\ell(j/u_i)\), \(y=v_\ell(j/v_i)\). Then
\[
 v_\ell(Z_i)=D s+M x+y,\qquad
 |M x+y|\le (M+1)H<D/2,\quad |y|\le H<M/2 .
\]
The nearest integer to \(v_\ell(Z_i)/D\) is s. Subtract Ds and take the nearest integer after division by M to get x, then the remainder is y. This gives S and the two **ordered ratios** \(r_i=j/u_i,\ t_i=j/v_i\) from an atom, even when \(v_\ell(Z_i)\) is negative. No prime from the original data can be hidden by cancellation across the digits: a zero exponent decodes to all three zero digits. Only the primes appearing in the rational number Z_i need to be considered.

## Exact remaining ambiguity and primitive representative

Let \(P_i\) be the observed mass of an atom, and write \(n_i\) for the multiplicity of its block type. Because the decoded ratios separate the block types at any fixed j, one has
\[
                         K_i=P_i S r_i t_i=n_i j^2 .
\]
Thus a known j gives every ordered size and its multiplicity. Even with j unknown, the decoded data determine a unique primitive representative. Let \(j_0\) be the least common multiple of the reduced numerators of all \(r_i,t_i\). Any valid j is a multiple of \(j_0\), and since a valid j exists, \(j_0^2\) divides all \(K_i\). The choice \(j=j_0\) already gives positive integer dimensions \(u_i=j_0/r_i,\ v_i=j_0/t_i\) and multiplicities \(n_i=K_i/j_0^2\). All remaining representatives are exactly
\[
 j=dj_0,\quad u_i=d u_i^{(0)},\quad v_i=d v_i^{(0)},\quad
 n_i=n_i^{(0)}/d^2,
\]
where d is a positive integer with \(d^2\) dividing the gcd of the primitive multiplicities (and with j within the prior bound). The total area stays S. Conversely these transformations leave every atom X and its total weight fixed: the block wire weight rises by \(2\log_2 d\) and each individual probability multiplies by \(d^2\), while multiplicity divides by \(d^2\). Therefore they preserve the whole curve, not just its saturation.

For example four 1×1 blocks with j=1 and one 2×2 block with j=2 both have S=4 and constant rate 2 in this placement, while their squared Frobenius norms are 4 and 8. This shows why the curve cannot in general recover the actual inner width or the norm \(jS\) without another datum. If one supplies the squared norm afterward, the recovered area immediately yields j. Exact conjugate samples sufficient to reconstruct the finite law are as in the preceding scalene inverse; no stability under approximate sampling or recovery of absolute address registration is asserted.
