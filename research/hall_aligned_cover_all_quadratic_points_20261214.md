# All quadratic points of the aligned Hall curve are Gaussian and degenerate

**Theorem.** The smooth projective aligned Hall curve given by

    r²+1=3k²,     w²=−3r⁴−3r²−1

has exactly four points of degree at most two over Q: (r,k,w)=(±i,0,±i), with independent signs. In particular no quadratic field has a nondegenerate common marked lift.

The [rank-zero result and finite bound](https://github.com/eliottcassidy2000/math/blob/2dce89afcd1f90616c8b5dc8fc7c532ccf73ba4b/research/hall_aligned_cover_finite_quadratic_global_lifts_rank_zero_20261214.md) use the three elliptic quotients. Rather than enumerating torsion in the genus-three Jacobian, retain which quotient reads the square coordinate z=r², and apply quadratic conjugation before forgetting that coordinate.

## The non-CM trace forces z to be rational

Any quadratic field K having a point must be imaginary and inert at 3, by the [exact local criteria](https://github.com/eliottcassidy2000/math/blob/f08eb4449351b9c55557d3b714ee29eb337d6903/research/hall_common_norm_lift_jacobian_and_quadratic_alignment_density_20261214.md). In particular sqrt(-3) is not in K. A point over r=infinity requires both 3 and -3 square, so cannot occur. If r=0 then k²=1/3 and w²=-1, impossible in a quadratic field. The case k=0 gives exactly the four stated points, so take k nonzero.

Let z=r² and let P be the image in E: y²=X(X²−3X+9) in shifted coordinates. The [third quotient](https://github.com/eliottcassidy2000/math/blob/f08eb4449351b9c55557d3b714ee29eb337d6903/research/hall_common_norm_lift_jacobian_and_quadratic_alignment_density_20261214.md) has X=−3/z−3. Its rational group is {O,T=(0,0)} by [2-isogeny descent](https://github.com/eliottcassidy2000/math/blob/f77cb5becf35b843e0c726f783a2fdd132254fb7/research/hall_noncm_factor_rank_zero_and_quadratic_lift_rank_gate_20261214.md). If σ is quadratic conjugation, the trace P+σP is in this group. If the trace is O, then X(σP)=X(P) and z is rational. If it is T, the addition-by-T formula is X(T−P)=9/X(P), obtained immediately by using the line through T and −P. Therefore

    −3(σz+1)/(σz) = 9/[−3(z+1)/z],

which gives σz=−z−1. But σz=(σr)² and z+1=3k², which would make (σr/k)²=−3. This contradicts the local condition at 3. Thus z is rational.

## A rational z must be seen by a rational Hall quotient

Now r,k,w have rational squares, and k,r are nonzero; w is also nonzero since −3z²−3z−1 never vanishes for rational z. The three signs under σ are therefore defined. If both rw and kw were nonrational, their signs would both be negative, so r and k have the same sign and w the opposite. If r,k are rational, r²+1=3k² would give a rational point on the conic (impossible even over Q₂). If r,k are both anti-invariant, then w is rational, impossible since w²=−3z²−3z−1 is strictly negative over R. Thus at least one of rw and kw is rational.

The two quotients are
* (x,y)=(-1−3z, 3rw) on E0: y²=x³+1;
* x=−6−9z on E1: y²=x³−27, with ordinate y=27kw.

By their known rank zero, only torsion matters. At 5 and 7 each has counts 6 and 12. Reduction excludes 5-primary torsion via the second count, or any other primary torsion except 2 and 3 via the first, so rational torsion has order dividing 6. On E0 the six displayed rational points are the origin and the points at x=−1,0,2. On E1 there is no rational 3-torsion: the 3-division equation is x(x³−108)=0, and neither x=0 nor a rational cube root of 108 gives a rational point. So its only finite rational point has x=3.

Consequently rationality of rw requires z in {0,−1/3,−1}; rationality of kw requires z=−1. The case z=−1/3 would force K=Q(sqrt(-3)), already excluded. The other two cases were handled above. The four Gaussian points are smooth and exhaust even the degenerate cases.

The crucial extra read over a rank bound is the **trace as a named point**, not its order: the nonzero trace would reflect z to −z−1, forcing the very squareclass prohibited by the local gate. This solves the quadratic-point problem for this auxiliary Hall curve, not Erdős #600.
