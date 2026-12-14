# The affine obstruction and the first balanced polynomial families of port conflicts

A port conflict at fixed center C is a solution a²+b²−z²=2C, with port labels a²−C and b²−C. The [port-only reduction](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md) leaves balanced conflicts at nonsquare 2C as the main unknown.

**Affine rigidity.** If there is any nonconstant rational affine polynomial address (a,b,z) for this equation, then 2C is a rational square, hence an integer square. Conversely if 2C is square there are balanced affine addresses, for example the twice-square offset identities. In particular the exact affine matching mechanism cannot give a positive-density matching at nonsquare 2C.

Proof: Write the address X+tV in the rational quadratic space with norm x²+y²−z². Its leading coefficient forces V to be null and its linear coefficient forces X perpendicular to V. Write V=(u,v,w); w≠0 and u²+v²=w². A rational orthonormal frame in the first two coordinates is (u/w,v/w), (−v/w,u/w). In this frame V=(w,0,w), so orthogonality makes the first and third coordinates of X equal. The norm of X is exactly the square of the second. For a converse balanced affine family with 2C square, C=2s² for integer s, so use one of the two known offset identities.

**Balanced quadratic conflicts exist at every positive integral center.** In particular the affine obstruction is not a claim that the remaining conflict set is finite. Write B for the polar bilinear form (with matrix diag(1,1,−1)). Let
$$X=(C,1,C-1),\quad V=(3,4,5),\quad W=(4,-3,0),\quad A=B(X,V)=9-2C.$$
The norm of X is 2C; V is null; B(V,W)=0 and the norm of W is 25. For even t put
$$X(t)=X+t A W-\left(t B(X,W)+25 A t^2/2\right)V.$$
These are integer coordinates and their norm remains 2C: the cross term with V cancels the linear term and the quadratic contribution of W. Since A is an odd nonzero integer, for sufficiently large t the absolute coordinate values are positive and strictly increasing along the even t progression, with limiting ratio 3:4:5. Their first two labels are distinct, positive, and different from C. They give Ω_C(√M) conflicts with both port roots comparable to M and at most M. They even give a matching of that size: restrict t to a short fixed-ratio interval near its upper value so the a- and b-root ranges are disjoint; each increases strictly. This quadratic construction reaches the balanced scale of the divisor question, but its density in the root window vanishes. It does not prevent a leading coefficient of 1 at fixed nonsquare centers.

The original offset matching and this quadratic family are thus separated by a rational null-axis test: affine moves can only remain in one perpendicular null plane; quadratic moves use the correction along V to preserve the norm.
